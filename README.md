# sindy-core — discover the equation, not just a fit

Sequentially thresholded least squares over a polynomial (+optional trig) library: state samples and derivatives in, a sparse readable ODE out, with threshold and residual RMS stated on the model.

Status: 0.1.0, MIT, zero dependencies, `#![forbid(unsafe_code)]`. Not yet on
crates.io at first push; the publish sequencer enqueues it and the manifest
version will match the registry when it lands. GitHub is canonical meanwhile.

## Why this exists (the negative space)
PySINDy / DataDrivenDiffEq.jl own this; crates.io `sindy` top hit was unrelated at scouting, `koopman-dmd` 128 dl. Rust had no equation-discovery core. The value is the readable equation plus honest degradation: add derivative noise and the residual says so (tested).

## API guide
`Library::poly2(dim)` / `poly2_trig(dim)`, `fit(xs, dxs, &lib, threshold) -> Model`, `model.equation(d)`, `model.predict(x)`, `derivatives(xs, dt)` central differences.

Run the proving ground: `cargo run --example proving` — deterministic numbers,
identical (to printed precision) on aarch64 and x86_64; see
`docs/PROVING-GROUND.md` for the measured verdict.

## Honest limitations
STLSQ only — no ensemble/bagging, no weak-form (integral) SINDy, which is the right tool under heavy measurement noise. Degree-2 library; rational terms (Michaelis–Menten) not included. Threshold choice is yours and it matters; the model records it.

## Near-miss routing — when NOT to use this
Need symbolic regression over arbitrary expression trees? `symreg-core`. Need forecasting without an equation? A state-space/Koopman tool. Need causal discovery? Different problem.

## Goes with
`symreg-core` (expression-tree sibling), `system-dynamics-core` (simulate the discovered equation as stocks/flows), `sensitivity-uq`, `noether-integrators` (integrate it preserving invariants).

## Help improve
Issues and PRs welcome, especially: a failing case with numbers, a sharper
theorem statement, or a fixture from your domain. If a claim in this README
does not reproduce, that is a bug in the README or the code — say which.

## References
Brunton, Proctor & Kutz, PNAS 2016 (SINDy); Rudy et al. 2017 (PDE-FIND). Scouting: TRENDING-SCOUT #24.
