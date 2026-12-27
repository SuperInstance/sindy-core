use sindy_core::{fit, Library};
fn main() {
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
    for d in 0..3 {
        println!("dx{d} = {}  (rms {:.6})", m.equation(d), m.residual_rms[d]);
    }
}
