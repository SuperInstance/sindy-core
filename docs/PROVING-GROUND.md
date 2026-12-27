# Proving ground — sindy-core

Measured 2026-12-27, `cargo run --example proving`, local x86_64; cross-arch checksum parity Thor aarch64 = ProArt x86_64 recorded in synergy NOTES sixth-C.

Lorenz recovered exactly: dx0=-10x0+10x1, dx1=28x0-x1-x0x2, dx2=-2.6667x2+x0x1, rms 0.0 on analytic derivatives, 7 nonzero terms. With derivative noise sigma~0.29 residual_rms rises >0.1 (test). Verdict: equation discovery exact in clean regime, degrades visibly not silently.
