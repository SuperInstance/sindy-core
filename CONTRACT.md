# CONTRACT — sindy-core
Agent-facing contract. If behaviour and this file disagree, that is a bug.

## Inputs
Sample rows xs, derivative rows dxs (same shape), library, threshold>0.
## Outputs
Model{coeffs per dimension, threshold, residual_rms}; equation strings; predict().
## Invariants (tested)
Lorenz recovered: 7 nonzero terms, coeffs within 0.05, rms<0.05 (analytic derivatives). Logistic exact to 1e-6. Noise raises residual_rms visibly.
## Refusals / errors
None on shape mismatch. Ridge 1e-10 in normal equations, stated.
## Determinism
No randomness except caller-seeded; no I/O; no clock. Same inputs, same outputs,
cross-architecture to printed precision.
