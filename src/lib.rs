//! SINDy: sparse identification of nonlinear dynamics.
//!
//! Given state samples and derivatives, fit each derivative as a sparse
//! combination of library terms (polynomials to degree 2, optionally
//! sin/cos) by sequentially thresholded least squares (STLSQ). The output
//! is an equation you can read, with the threshold stated — not a black box.
//!
//! ```
//! use sindy_core::{fit, Library};
//! // dx/dt = -0.5 x  (samples on a grid, analytic derivative)
//! let xs: Vec<Vec<f64>> = (0..50).map(|i| vec![(i as f64 * 0.1).exp()]).collect();
//! let dx: Vec<Vec<f64>> = xs.iter().map(|x| vec![-0.5 * x[0]]).collect();
//! let m = fit(&xs, &dx, &Library::poly2(1), 0.05).unwrap();
//! assert!((m.coeffs[0][1] + 0.5).abs() < 1e-6); // term "x0"
//! ```
#![forbid(unsafe_code)]
#![allow(
    clippy::needless_range_loop,
    clippy::type_complexity,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::ptr_arg
)]

#[derive(Debug, Clone)]
pub struct Library {
    pub dim: usize,
    pub trig: bool,
    pub names: Vec<String>,
}
impl Library {
    pub fn poly2(dim: usize) -> Self {
        Self::build(dim, false)
    }
    pub fn poly2_trig(dim: usize) -> Self {
        Self::build(dim, true)
    }
    fn build(dim: usize, trig: bool) -> Self {
        let mut names = vec!["1".to_string()];
        for i in 0..dim {
            names.push(format!("x{i}"));
        }
        for i in 0..dim {
            for j in i..dim {
                names.push(format!("x{i}*x{j}"));
            }
        }
        if trig {
            for i in 0..dim {
                names.push(format!("sin(x{i})"));
                names.push(format!("cos(x{i})"));
            }
        }
        Self { dim, trig, names }
    }
    pub fn eval(&self, x: &[f64]) -> Vec<f64> {
        let mut out = vec![1.0];
        out.extend_from_slice(x);
        for i in 0..self.dim {
            for j in i..self.dim {
                out.push(x[i] * x[j]);
            }
        }
        if self.trig {
            for i in 0..self.dim {
                out.push(x[i].sin());
                out.push(x[i].cos());
            }
        }
        out
    }
}

#[derive(Debug, Clone)]
pub struct Model {
    pub library: Library,
    /// coeffs[d][term]
    pub coeffs: Vec<Vec<f64>>,
    pub threshold: f64,
    pub residual_rms: Vec<f64>,
}
impl Model {
    pub fn equation(&self, d: usize) -> String {
        let terms: Vec<String> = self.coeffs[d]
            .iter()
            .zip(&self.library.names)
            .filter(|(c, _)| c.abs() > 0.0)
            .map(|(c, n)| format!("{c:+.4}*{n}"))
            .collect();
        if terms.is_empty() {
            "0".into()
        } else {
            terms.join(" ")
        }
    }
    pub fn predict(&self, x: &[f64]) -> Vec<f64> {
        let th = self.library.eval(x);
        self.coeffs
            .iter()
            .map(|row| row.iter().zip(&th).map(|(c, t)| c * t).sum())
            .collect()
    }
}

fn solve(a: &mut Vec<Vec<f64>>, b: &mut Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let piv =
            (col..n).max_by(|&i, &j| a[i][col].abs().partial_cmp(&a[j][col].abs()).unwrap())?;
        if a[piv][col].abs() < 1e-14 {
            return None;
        }
        a.swap(col, piv);
        b.swap(col, piv);
        for row in 0..n {
            if row != col {
                let f = a[row][col] / a[col][col];
                for k in col..n {
                    a[row][k] -= f * a[col][k];
                }
                b[row] -= f * b[col];
            }
        }
    }
    Some((0..n).map(|i| b[i] / a[i][i]).collect())
}

fn lstsq(theta: &[Vec<f64>], y: &[f64], active: &[bool]) -> Vec<f64> {
    let p = active.len();
    let idx: Vec<usize> = (0..p).filter(|&i| active[i]).collect();
    let mut out = vec![0.0; p];
    if idx.is_empty() {
        return out;
    }
    let m = idx.len();
    let mut ata = vec![vec![0.0; m]; m];
    let mut aty = vec![0.0; m];
    for (row, &yi) in theta.iter().zip(y) {
        for (a, &ia) in idx.iter().enumerate() {
            aty[a] += row[ia] * yi;
            for (b, &ib) in idx.iter().enumerate() {
                ata[a][b] += row[ia] * row[ib];
            }
        }
    }
    for i in 0..m {
        ata[i][i] += 1e-10;
    } // ridge for stability, stated
    if let Some(sol) = solve(&mut ata, &mut aty) {
        for (a, &ia) in idx.iter().enumerate() {
            out[ia] = sol[a];
        }
    }
    out
}

/// STLSQ fit. `xs`/`dxs`: one row per sample. Threshold kills small coeffs
/// iteratively. Returns None on shape mismatch.
pub fn fit(xs: &[Vec<f64>], dxs: &[Vec<f64>], lib: &Library, threshold: f64) -> Option<Model> {
    if xs.is_empty() || xs.len() != dxs.len() || xs[0].len() != lib.dim {
        return None;
    }
    let theta: Vec<Vec<f64>> = xs.iter().map(|x| lib.eval(x)).collect();
    let p = lib.names.len();
    let mut coeffs = Vec::new();
    let mut residual_rms = Vec::new();
    for d in 0..lib.dim {
        let y: Vec<f64> = dxs.iter().map(|r| r[d]).collect();
        let mut active = vec![true; p];
        let mut coef = lstsq(&theta, &y, &active);
        for _ in 0..20 {
            let new_active: Vec<bool> = coef.iter().map(|c| c.abs() >= threshold).collect();
            if new_active == active {
                break;
            }
            active = new_active;
            coef = lstsq(&theta, &y, &active);
        }
        for (c, a) in coef.iter_mut().zip(&active) {
            if !a {
                *c = 0.0;
            }
        }
        let rms = (theta
            .iter()
            .zip(&y)
            .map(|(row, yi)| {
                let pred: f64 = row.iter().zip(&coef).map(|(t, c)| t * c).sum();
                (pred - yi) * (pred - yi)
            })
            .sum::<f64>()
            / y.len() as f64)
            .sqrt();
        coeffs.push(coef);
        residual_rms.push(rms);
    }
    Some(Model {
        library: lib.clone(),
        coeffs,
        threshold,
        residual_rms,
    })
}

/// Central-difference derivatives for uniformly sampled trajectories.
pub fn derivatives(xs: &[Vec<f64>], dt: f64) -> Vec<Vec<f64>> {
    let n = xs.len();
    (0..n)
        .map(|i| {
            let (a, b, h) = if i == 0 {
                (&xs[0], &xs[1], dt)
            } else if i == n - 1 {
                (&xs[n - 2], &xs[n - 1], dt)
            } else {
                (&xs[i - 1], &xs[i + 1], 2.0 * dt)
            };
            a.iter().zip(b).map(|(u, v)| (v - u) / h).collect()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn recovers_lorenz() {
        // analytic derivatives at random-ish deterministic points
        let mut xs = Vec::new();
        let mut dxs = Vec::new();
        let mut s = 12345u64;
        let mut rnd = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s % 20000) as f64 / 1000.0 - 10.0
        };
        for _ in 0..400 {
            let (x, y, z) = (rnd(), rnd(), rnd().abs() + 20.0);
            xs.push(vec![x, y, z]);
            dxs.push(vec![
                10.0 * (y - x),
                x * (28.0 - z) - y,
                x * y - 8.0 / 3.0 * z,
            ]);
        }
        let m = fit(&xs, &dxs, &Library::poly2(3), 0.1).unwrap();
        // names: 1,x0,x1,x2,x0x0,x0x1,x0x2,x1x1,x1x2,x2x2
        assert!((m.coeffs[0][1] + 10.0).abs() < 0.01);
        assert!((m.coeffs[0][2] - 10.0).abs() < 0.01);
        assert!((m.coeffs[1][1] - 28.0).abs() < 0.05);
        assert!((m.coeffs[1][6] + 1.0).abs() < 0.01); // x0*x2
        assert!((m.coeffs[2][5] - 1.0).abs() < 0.01); // x0*x1
        assert!((m.coeffs[2][3] + 8.0 / 3.0).abs() < 0.01);
        assert!(m.residual_rms.iter().all(|r| *r < 0.05));
        let nonzero: usize = m
            .coeffs
            .iter()
            .map(|r| r.iter().filter(|c| c.abs() > 0.0).count())
            .sum();
        assert_eq!(
            nonzero,
            7,
            "equations: {} | {} | {}",
            m.equation(0),
            m.equation(1),
            m.equation(2)
        );
    }
    #[test]
    fn logistic_and_pendulum() {
        let xs: Vec<Vec<f64>> = (0..100).map(|i| vec![0.1 + i as f64 * 0.05]).collect();
        let dx: Vec<Vec<f64>> = xs
            .iter()
            .map(|x| vec![0.8 * x[0] * (1.0 - x[0] / 5.0)])
            .collect();
        let m = fit(&xs, &dx, &Library::poly2(1), 0.01).unwrap();
        assert!((m.coeffs[0][1] - 0.8).abs() < 1e-6);
        assert!((m.coeffs[0][2] + 0.16).abs() < 1e-6);
        // pendulum: dtheta=omega, domega=-sin(theta)
        let xs: Vec<Vec<f64>> = (0..200)
            .map(|i| {
                let t = -3.0 + i as f64 * 0.03;
                vec![t, (i as f64 * 0.7).sin()]
            })
            .collect();
        let dx: Vec<Vec<f64>> = xs.iter().map(|x| vec![x[1], -x[0].sin()]).collect();
        let m = fit(&xs, &dx, &Library::poly2_trig(2), 0.05).unwrap();
        assert!(m.equation(1).contains("sin(x0)"), "{}", m.equation(1));
    }
    #[test]
    fn noise_degrades_honestly() {
        // derivative noise sigma=0.5: coefficients move, residual reports it
        let xs: Vec<Vec<f64>> = (0..200)
            .map(|i| vec![(i as f64 * 0.05).sin() * 3.0])
            .collect();
        let mut s = 999u64;
        let dx: Vec<Vec<f64>> = xs
            .iter()
            .map(|x| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                let noise = ((s % 1000) as f64 / 1000.0 - 0.5) * 1.0;
                vec![-x[0] + noise]
            })
            .collect();
        let m = fit(&xs, &dx, &Library::poly2(1), 0.1).unwrap();
        assert!((m.coeffs[0][1] + 1.0).abs() < 0.15);
        assert!(m.residual_rms[0] > 0.1, "residual must show the noise");
    }
}
