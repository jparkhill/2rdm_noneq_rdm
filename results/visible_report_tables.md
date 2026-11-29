
**Stage 1 visibility diagnostics and RHS cost (H4/STO-3G, M=8, N=4; FCI Gibbs kT=0.5)**

| quantity | value [count or s] | reference [count or s] | note |
|---|---|---|---|
| rank(C_3) (γ3 → dγ2/dt), tol 1e-8 | 773 | 784 | domain dim 3136; rank/domain 0.246 |
| rank(C_4) (γ4 → dγ3/dt), tol 1e-8 | 3112 | 3136 | domain dim 4900; rank/domain 0.635 |
| Krylov dim vs iteration, k=3, J_3 (closed rank-3 flow, lambda_4=0, linearised at Gibbs) | 773 → 1546 → 2309 → 2844 → 2999 → 3024 → 3024 | 3136 | saturates at 96.4% of the full space after 5 iteration(s) |
| Krylov dim vs iteration, k=3, D_3 (bare exact drift) | 773 → 1546 → 2309 → 2836 → 2991 → 3011 → 3011 | 3136 | saturates at 96.0% of the full space after 5 iteration(s) |
| Krylov dim vs iteration, k=4, L_4 = exact -i[H,.] (gamma_5 = 0 at N = 4) | 3112 → 4865 → 4865 | 4900 | saturates at 99.3% of the full space after 1 iteration(s) |
| visible fraction of exact |λ3|² / |λ4|², ground | 0.655 / 0.327 | 1 | |λ3| 0.067, |λ4| 0.011 (packed norms) |
| visible fraction of exact |λ3|² / |λ4|², kicked ground | 0.665 / 0.349 | 1 | |λ3| 0.067, |λ4| 0.011 (packed norms) |
| visible fraction of exact |λ3|² / |λ4|², Gibbs kT=0.5 | 0.504 / 0.411 | 1 | |λ3| 0.032, |λ4| 0.015 (packed norms) |
| visible fraction of exact |λ3|² / |λ4|², kicked Gibbs kT=0.5 | 0.531 / 0.433 | 1 | |λ3| 0.032, |λ4| 0.015 (packed norms) |
| s per RHS, M=8, kicked ground: rank 3 (rate_herm, CUDA graph) | 0.0123 | 0.0123 | ratio to rank 3: 1.00 |
| s per RHS, M=8, kicked ground: F0+P (eager) | 0.0124 | 0.0123 | ratio to rank 3: 1.00 |
| s per RHS, M=8, kicked ground: F0+delta_H (graph) | 0.00302 | 0.0123 | ratio to rank 3: 0.24 |
| s per RHS, M=8, kicked ground: F0+delta_H+T (graph) | 0.00904 | 0.0123 | ratio to rank 3: 0.73 |
| s per RHS, M=8, kicked ground: (X,Phi) L=1 (graph) | 0.0167 | 0.0123 | ratio to rank 3: 1.35 |
| s per RHS, M=8, kicked ground: (X,Phi)+T L=1 (graph) | 0.0224 | 0.0123 | ratio to rank 3: 1.82 |
| s per RHS, M=8, kicked Gibbs: rank 3 (rate_herm, CUDA graph) | 0.0124 | 0.0124 | ratio to rank 3: 1.00 |
| s per RHS, M=8, kicked Gibbs: F0+P (eager) | 0.0116 | 0.0124 | ratio to rank 3: 0.94 |
| s per RHS, M=8, kicked Gibbs: F0+delta_H (graph) | 0.00304 | 0.0124 | ratio to rank 3: 0.25 |
| s per RHS, M=8, kicked Gibbs: F0+delta_H+T (graph) | 0.00742 | 0.0124 | ratio to rank 3: 0.60 |
| s per RHS, M=8, kicked Gibbs: (X,Phi) L=1 (graph) | 0.0168 | 0.0124 | ratio to rank 3: 1.35 |
| s per RHS, M=8, kicked Gibbs: (X,Phi)+T L=1 (graph) | 0.0227 | 0.0124 | ratio to rank 3: 1.82 |
| s per RHS, M=8, kicked ground: (X,Phi) L=2 (graph) | 0.0167 | 0.0123 | ratio to rank 3: 1.36 |
| s per RHS, M=8, kicked ground: (X,Phi)+T L=2 (graph) | 0.0221 | 0.0123 | ratio to rank 3: 1.80 |
| s per RHS, M=8, kicked Gibbs: (X,Phi) L=2 (graph) | 0.0168 | 0.0124 | ratio to rank 3: 1.35 |
| s per RHS, M=8, kicked Gibbs: (X,Phi)+T L=2 (graph) | 0.022 | 0.0124 | ratio to rank 3: 1.77 |
| s per RHS, M=8, kicked ground: (X,Phi) L=3 (graph) | 0.0168 | 0.0123 | ratio to rank 3: 1.37 |
| s per RHS, M=8, kicked ground: (X,Phi)+T L=3 (graph) | 0.022 | 0.0123 | ratio to rank 3: 1.79 |
| s per RHS, M=8, kicked Gibbs: (X,Phi) L=3 (graph) | 0.0168 | 0.0123 | ratio to rank 3: 1.36 |
| s per RHS, M=8, kicked Gibbs: (X,Phi)+T L=3 (graph) | 0.0229 | 0.0123 | ratio to rank 3: 1.86 |
| synthetic M=8: Φ-equation total (core+dsep+C3+lift) | 0.0481 | 0.0342 | core 0.0332, dsep 0.0065, C3 0.0020, lift 0.0063 s; ratio to rank 3 1.41 |
| synthetic M=10: Φ-equation total (core+dsep+C3+lift) | 0.0532 | 0.0422 | core 0.0381, dsep 0.0065, C3 0.0036, lift 0.0049 s; ratio to rank 3 1.26 |
| synthetic M=12: Φ-equation total (core+dsep+C3+lift) | 0.138 | 0.103 | core 0.1030, dsep 0.0135, C3 0.0082, lift 0.0137 s; ratio to rank 3 1.35 |
| synthetic M=14: Φ-equation total (core+dsep+C3+lift) | 0.397 | 0.312 | core 0.3118, dsep 0.0326, C3 0.0201, lift 0.0328 s; ratio to rank 3 1.28 |
| synthetic M=16: Φ-equation total (core+dsep+C3+lift) | 0.881 | 0.697 | core 0.6997, dsep 0.0695, C3 0.0395, lift 0.0728 s; ratio to rank 3 1.27 |
| effective exponent M=8→10 | (X,Φ) 0.45 | rank 3 0.94 | d log t / d log M between the two sizes |
| effective exponent M=10→12 | (X,Φ) 5.25 | rank 3 4.89 | d log t / d log M between the two sizes |
| effective exponent M=12→14 | (X,Φ) 6.84 | rank 3 7.19 | d log t / d log M between the two sizes |
| effective exponent M=14→16 | (X,Φ) 5.97 | rank 3 6.03 | d log t / d log M between the two sizes |

Tolerance for all ranks/dimensions: singular value > 1e-8 × largest. k=3 generators: J_3 = Jacobian of the closed λ4=0 rank-3 flow at the Gibbs γ3 (5-point stencil, exact for a quartic) and D_3 = bare exact drift. k=4: exact −i[H,·] (γ5=0 at N=4, γ4 ≅ ρ). Timings: complex128, CUDA graphs, best of several; the synthetic rows use random tensors as in docs/RANK3-PROPAGATION.md and exclude the O(M^6) F0 part.

**200 a.u. kicked propagation summary (kick exp(-i 0.3 μ_x) on the FCI state; no bath)**

| state | model | status | dipole rms err 0–5 [a.u.] | dipole rms err 0–25 [a.u.] | dipole rms err 25–50 [a.u.] | dipole rms err 100–200 [a.u.] | spectrum cosine | spectrum cosine, 100 a.u. window | max |Tr γ1 − N| | max |Tr γ2 − N(N−1)| | min eig D | min eig Q | min eig G | max |E(t) − E(0)| [Ha] | first t with eig < −1e-3 [a.u.] | Θ round-trip |ΔX|/|X| | Θ round-trip |Δφ|/|φ| | spectrum peaks, 200 a.u. window: ω (amplitude) [Ha (a.u.)] | spectrum peaks, 100 a.u. window: ω (amplitude) [Ha (a.u.)] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Gibbs | exact FCI | ok | 0 | 0 | 0 | 0 | 1 | 1 | 1.73e-14 | 4.97e-14 | 0.0104 | 0.0177 | 0.0352 | 6.22e-14 |  |  |  | 0.820 (0.165); 0.444 (0.072); 0.542 (0.042); 0.632 (0.034); 0.899 (0.033) | 0.816 (0.176); 0.463 (0.073); 0.996 (0.024); 0.636 (0.021); 1.483 (0.003) |
| Gibbs | F0+P (rank 2, λ3=0) | ok | 0.00878 | 0.0662 | 0.276 | 0.196 | 0.484 | 0.634 | 1.33e-14 | 3.91e-14 | -0.00103 | 0.00555 | 0.0139 | 0.000188 | 69 | 7.28e-13 | 0 | 0.907 (0.155); 0.569 (0.055); 0.703 (0.050); 0.761 (0.044); 0.444 (0.041) | 0.910 (0.151); 0.738 (0.070); 0.628 (0.047); 0.486 (0.027); 0.377 (0.017) |
| Gibbs | rank 3 (λ4=0) | ok | 0.00213 | 0.0247 | 0.131 | 0.214 | 0.85 | 0.96 | 3.58e-12 | 1.07e-11 | 0.00432 | 0.00667 | 0.033 | 0.0015 |  |  |  | 0.801 (0.120); 0.467 (0.047); 0.934 (0.044); 0.365 (0.028); 0.608 (0.025) | 0.800 (0.145); 0.455 (0.044); 0.604 (0.023); 1.075 (0.008); 1.412 (0.001) |
| Gibbs | (X,Φ)+T, L=1 [new EOM] | DIVERGED at t=32.30 (stopped at t=32.3) | 0.00502 | 0.0995 |  |  |  |  | 3.55e-15 | 1.07e-14 | -4.6 | -4.13 | -6.77 | 3.02e-14 | 11 | 1.07e-11 | 3.52e-10 |  |  |
| Gibbs | (X,Φ)+T, L=2 | DIVERGED at t=7.20 (stopped at t=7.2) | 0.00958 |  |  |  |  |  | 3.55e-15 | 1.07e-14 | -4.57 | -4.5 | -7.83 | 2.31e-14 | 4 |  |  |  |  |
| Gibbs | (X,Φ)+T, L=3 | DIVERGED at t=8.00 (stopped at t=8.0) | 0.0282 |  |  |  |  |  | 8.88e-16 | 3.55e-15 | -5.1 | -5.29 | -10.7 | 2.31e-14 | 3 |  |  |  |  |
| Gibbs | (X,Φ) L=1, no T [ablation] | DIVERGED at t=32.90 (stopped at t=32.9) | 0.00502 | 0.131 |  |  |  |  | 2.66e-15 | 7.11e-15 | -3.43 | -3.23 | -6.44 | 2.84e-14 | 7 |  |  |  |  |
| Gibbs | (X,Φ)+T L=1 + frozen hidden λ3(0) [diagnostic] | DIVERGED at t=44.00 (stopped at t=44.0) | 0.00321 | 0.0713 |  |  |  |  | 3.55e-15 | 1.07e-14 | -6.53 | -6.15 | -15 | 3.02e-14 | 15.5 |  |  |  |  |
| Gibbs | (X,Φ)+T L=1, lift rcond 0.03 [variant] | DIVERGED at t=81.60 (stopped at t=81.6) | 0.00449 | 0.086 | 0.186 |  |  |  | 4.44e-15 | 1.42e-14 | -5.06 | -5.62 | -8.92 | 4.53e-14 | 30.5 |  |  |  |  |
| Gibbs | (X,Φ)+T L=3, lift rcond 0.03 [variant] | DIVERGED at t=71.90 (stopped at t=71.9) | 0.00329 | 0.0345 | 0.217 |  |  |  | 2.22e-15 | 7.11e-15 | -4.38 | -4.15 | -7.02 | 3.02e-14 | 32.5 |  |  |  |  |
| Gibbs | exact oscillation rms in each window (scale for the rms errors) |  | 0.197 | 0.184 | 0.134 | 0.126 |  |  |  |  |  |  |  |  |  |  |  |  |  |
| ground | exact FCI | ok | 0 | 0 | 0 | 0 | 1 | 1 | 6.31e-13 | 1.89e-12 | 9e-10 | 1.85e-09 | -4.11e-16 | 8.93e-13 |  |  |  | 0.381 (0.146); 1.492 (0.023); 0.542 (0.017); 1.162 (0.009); 0.938 (0.006) | 0.384 (0.146); 1.491 (0.023); 0.534 (0.016); 1.161 (0.013); 0.777 (0.006) |
| ground | F0+P (rank 2, λ3=0) | DIVERGED at t=133.10 (stopped at t=133.1) | 0.0124 | 0.0382 | 0.104 |  |  | 0.788 | 2.13e-14 | 6.22e-14 | -9.34 | -9.45 | -10.4 | 0.064 | 0.5 | 6.98e-13 | 0 |  | 0.471 (0.136); 0.384 (0.118); 0.879 (0.041); 1.397 (0.024); 0.753 (0.017) |
| ground | rank 3 (λ4=0) | DIVERGED at t=106.00 (stopped at t=106.0) | 0.000502 | 0.00255 | 0.0253 |  |  | 0.877 | 1.59e-12 | 4.76e-12 | -1.77 | -1.77 | -2.64 | 0.18 | 2.5 |  |  |  | 0.439 (0.090); 0.369 (0.083); 0.228 (0.026); 0.738 (0.022); 0.643 (0.015) |
| ground | (X,Φ)+T, L=1 [new EOM] | DIVERGED at t=26.10 (stopped at t=26.1) | 0.00816 | 0.508 |  |  |  |  | 9.77e-15 | 2.84e-14 | -9.97 | -10.7 | -15 | 6.48e-14 | 1.5 | 4.83e-11 | 1.73e-09 |  |  |
| ground | (X,Φ)+T, L=2 | DIVERGED at t=9.10 (stopped at t=9.1) | 0.000412 |  |  |  |  |  | 4.44e-15 | 1.24e-14 | -9 | -8.83 | -11.7 | 6.13e-14 | 2 |  |  |  |  |
| ground | (X,Φ)+T, L=3 | DIVERGED at t=6.30 (stopped at t=6.3) | 0.0121 |  |  |  |  |  | 7.11e-15 | 2.13e-14 | -4.37 | -4.94 | -9.26 | 4.17e-14 | 1.5 |  |  |  |  |
| ground | (X,Φ) L=1, no T [ablation] | DIVERGED at t=24.90 (stopped at t=24.9) | 0.0111 |  |  |  |  |  | 7.11e-15 | 2.13e-14 | -6.49 | -6.51 | -10.4 | 5.86e-14 | 1 | 9.04e-13 | 1.17e-11 |  |  |
| ground | F0+δ_H+T, no Φ [ablation] | DIVERGED at t=124.70 (stopped at t=124.7) | 0.0029 | 0.0419 | 0.105 |  |  | 0.68 | 1.24e-14 | 3.55e-14 | -9.55 | -9.9 | -9.32 | 5.6e-14 | 1 | 7.49e-13 | 0 |  | 0.479 (0.160); 0.369 (0.104); 0.894 (0.061); 1.389 (0.026); 0.235 (0.010) |
| ground | (X,Φ)+T L=1 + frozen hidden λ3(0) [diagnostic] | DIVERGED at t=26.30 (stopped at t=26.3) | 0.016 | 0.367 |  |  |  |  | 6.22e-15 | 2.13e-14 | -7.83 | -7.81 | -10.1 | 6.22e-14 | 2 |  |  |  |  |
| ground | exact oscillation rms in each window (scale for the rms errors) |  | 0.0406 | 0.102 | 0.105 | 0.106 |  |  |  |  |  |  |  |  |  |  |  |  |  |

All spectra from the same bath-free FCI states with identical sampling, window and padding. Rank-2 flows RK4 dt as launched (0.01 or 0.02; both agree to the printed digits over 20 a.u.), rank 3 dt = 0.02 with symmetry projection. Θ round trips at dt = 0.01 and 0.005 (the smaller is shown; both are in the method section).

**Short-time sum rules R_n = dⁿr/dtⁿ(0) of the dipole linear response (tools/sumrules.py protocol)**

| state | fit protocol | model | R_1 [relative error] | R_2 [absolute (exact 0)] | R_3 [relative error] | R_4 [absolute (exact 0)] | R_5 [relative error] |
|---|---|---|---|---|---|---|---|
| Gibbs | long | exact traj (fit) | 6.13e-07 | 9.84e-09 | 1.6e-06 | 4.12e-05 | 0.00206 |
| Gibbs | long | (X,Phi)+T L=1 | 6.13e-07 | 9.89e-09 | 0.000295 | 4.28e-05 | 0.00646 |
| Gibbs | long | (X,Phi) L=1 | 6.13e-07 | 9.89e-09 | 0.000295 | 4.28e-05 | 0.00646 |
| Gibbs | long | F0+P | 6.13e-07 | -1.07e-09 | 0.013 | -2.12e-06 | 0.0205 |
| Gibbs | long | F0+delta_H | 6.13e-07 | 1.61e-09 | 0.013 | 1.32e-05 | 0.0198 |
| Gibbs | long | F0+delta_H+T | 6.13e-07 | 1.61e-09 | 0.013 | 1.32e-05 | 0.0198 |
| Gibbs | long | rank 3 | 0.000972 | -3.95e-09 | 0.00432 | -2.28e-05 | 0.033 |
| Gibbs | long | rank 3+P | 6.13e-07 | -3.5e-09 | 0.000382 | -2.33e-05 | 0.0148 |
| Gibbs | short | exact traj (fit) | 6.08e-07 | 6.18e-06 | 0.00272 |  |  |
| Gibbs | short | (X,Phi)+T L=1 | 6.13e-07 | -2.2e-07 | 8.19e-05 |  |  |
| Gibbs | short | (X,Phi) L=1 | 6.13e-07 | -2.2e-07 | 8.19e-05 |  |  |
| Gibbs | short | F0+P | 6.12e-07 | 4.65e-07 | 0.0134 |  |  |
| Gibbs | short | F0+delta_H | 6.13e-07 | -1.85e-07 | 0.0129 |  |  |
| Gibbs | short | F0+delta_H+T | 6.13e-07 | -1.85e-07 | 0.0129 |  |  |
| Gibbs | short | rank 3 | 0.000972 | -1.26e-07 | 0.00446 |  |  |
| Gibbs | short | rank 3+P | 6.13e-07 | -4.69e-07 | 7.22e-05 |  |  |
| ground | long | exact traj (fit) | 3.47e-07 | 2.11e-07 | 5.14e-05 |  |  |
| ground | long | (X,Phi)+T L=1 | 3.43e-07 | -2.54e-10 | 0.000775 |  |  |
| ground | long | (X,Phi) L=1 | 3.43e-07 | -1.42e-09 | 0.00329 |  |  |
| ground | long | F0+P | 3.43e-07 | -1.25e-09 | 0.00874 |  |  |
| ground | long | F0+delta_H | 3.43e-07 | 5.61e-09 | 0.00874 |  |  |
| ground | long | F0+delta_H+T | 3.43e-07 | -7.87e-09 | 0.0194 |  |  |
| ground | long | rank 3 | 0.00125 | 1.22e-08 | 0.0099 |  |  |
| ground | long | rank 3+P | 3.43e-07 | -1.3e-08 | 0.000187 |  |  |
| ground | short | exact traj (fit) | 3.16e-07 | -4.29e-06 | 0.0118 |  |  |
| ground | short | (X,Phi)+T L=1 | 3.42e-07 | -3.79e-07 | 0.0014 |  |  |
| ground | short | (X,Phi) L=1 | 3.43e-07 | 2.07e-07 | 0.00274 |  |  |
| ground | short | F0+P | 3.42e-07 | -6.45e-07 | 0.0101 |  |  |
| ground | short | F0+delta_H | 3.42e-07 | -1.13e-07 | 0.00872 |  |  |
| ground | short | F0+delta_H+T | 3.42e-07 | 5.84e-08 | 0.0198 |  |  |
| ground | short | rank 3 | 0.00125 | -9.78e-07 | 0.00799 |  |  |
| ground | short | rank 3+P | 3.44e-07 | 6.2e-07 | 0.00105 |  |  |
| Gibbs | long | exact traj (fit) | 6.13e-07 | 8.89e-09 | 1.48e-06 | 3.23e-05 | 0.00162 |
| Gibbs | long | (X,Phi)+T L=2 | 6.13e-07 | -3.63e-09 | 0.000543 | -1.93e-05 | 0.0209 |
| Gibbs | long | (X,Phi) L=2 | 6.13e-07 | -3.63e-09 | 0.000543 | -1.93e-05 | 0.0209 |
| Gibbs | short | exact traj (fit) | 6.08e-07 | 5.67e-06 | 0.0023 |  |  |
| Gibbs | short | (X,Phi)+T L=2 | 6.12e-07 | 5.48e-07 | 0.000964 |  |  |
| Gibbs | short | (X,Phi) L=2 | 6.12e-07 | 5.48e-07 | 0.000964 |  |  |
| ground | long | exact traj (fit) | 3.47e-07 | 2.1e-07 | 5.13e-05 |  |  |
| ground | long | (X,Phi)+T L=2 | 3.43e-07 | 5.02e-09 | 0.000277 |  |  |
| ground | long | (X,Phi) L=2 | 3.43e-07 | -5.69e-11 | 0.0014 |  |  |
| ground | short | exact traj (fit) | 3.17e-07 | -4.29e-06 | 0.0122 |  |  |
| ground | short | (X,Phi)+T L=2 | 3.44e-07 | 2.37e-07 | 0.000996 |  |  |
| ground | short | (X,Phi) L=2 | 3.43e-07 | 1.52e-08 | 0.00142 |  |  |
| Gibbs | long | exact traj (fit) | 6.13e-07 | 8.89e-09 | 1.48e-06 | 3.23e-05 | 0.00162 |
| Gibbs | long | (X,Phi)+T L=3 | 6.13e-07 | -2.91e-09 | 0.00046 | -1.12e-05 | 0.0175 |
| Gibbs | long | (X,Phi) L=3 | 6.13e-07 | -2.91e-09 | 0.00046 | -1.12e-05 | 0.0175 |
| Gibbs | short | exact traj (fit) | 6.08e-07 | 5.67e-06 | 0.0023 |  |  |
| Gibbs | short | (X,Phi)+T L=3 | 6.12e-07 | 6.1e-07 | 0.00104 |  |  |
| Gibbs | short | (X,Phi) L=3 | 6.12e-07 | 6.1e-07 | 0.00104 |  |  |
| ground | long | exact traj (fit) | 3.47e-07 | 2.1e-07 | 5.13e-05 |  |  |
| ground | long | (X,Phi)+T L=3 | 3.43e-07 | 3.77e-09 | 0.000387 |  |  |
| ground | long | (X,Phi) L=3 | 3.43e-07 | -6.51e-09 | 0.000277 |  |  |
| ground | short | exact traj (fit) | 3.17e-07 | -4.29e-06 | 0.0122 |  |  |
| ground | short | (X,Phi)+T L=3 | 3.43e-07 | -1.73e-07 | 3.59e-05 |  |  |
| ground | short | (X,Phi) L=3 | 3.44e-07 | 3.8e-07 | 0.000517 |  |  |

Ground-state rows report R_1..R_3 only. R_5 errors below ~0.4% are at the long fit's resolution; the short window resolves R_1, R_2 well and R_3 to ~2%.

**Rate-level errors at exact states (ground truth: FCI −i[H,ρ] and −[H,[H,ρ]])**

| levels L | state | visible |λ3|² fraction | |dΦ/dt| exact [a.u.] | error, exact λ3 with λ4=0 [a.u.] | error, model [a.u.] | |d²X/dt² error| (X,Φ) [a.u.] | |d²X/dt² error| F0+P [a.u.] | |d²X/dt²| exact [a.u.] |
|---|---|---|---|---|---|---|---|---|
| 1 | kicked ground | 0.665 | 0.0383 | 0.00419 | 0.0546 | 0.0534 | 0.117 | 0.64 |
| 1 | kicked Gibbs | 0.531 | 0.0112 | 0.00817 | 0.0181 | 0.0167 | 0.0509 | 0.474 |
| 1 | ground | 0.655 | 8.12e-16 | 0.00421 | 0.0556 | 0.0546 | 0.0983 | 0 |
| 1 | Gibbs | 0.504 | 2.48e-14 | 0.00821 | 0.0191 | 0.0177 | 0.0492 | 0 |
| 2 | kicked ground | 0.844 | 0.0383 | 0.00419 | 0.015 | 0.0146 | 0.117 | 0.64 |
| 2 | kicked Gibbs | 0.672 | 0.0112 | 0.00817 | 0.0132 | 0.0122 | 0.0509 | 0.474 |
| 2 | ground | 0.834 | 3.07e-16 | 0.00421 | 0.0159 | 0.0154 | 0.0983 | 0 |
| 2 | Gibbs | 0.644 | 1.57e-14 | 0.00821 | 0.0136 | 0.0125 | 0.0492 | 0 |
| 3 | kicked ground | 0.982 | 0.0383 | 0.00419 | 0.00514 | 0.00484 | 0.117 | 0.64 |
| 3 | kicked Gibbs | 0.897 | 0.0112 | 0.00817 | 0.00973 | 0.00911 | 0.0509 | 0.474 |
| 3 | ground | 0.977 | 5.4e-16 | 0.00421 | 0.00507 | 0.00474 | 0.0983 | 0 |
| 3 | Gibbs | 0.868 | 3.85e-15 | 0.00821 | 0.0109 | 0.0102 | 0.0492 | 0 |

With exact λ3 and exact γ4 the formula reproduces the exact dΦ/dt to 1e-10 relative (derivation check, results/visible_checks_H4_L1.log).

**Extensivity screen at the rate level: product states of H3 ⊕ (non-interacting 1-electron fragment), against isolated H3**

| state | Φ scale c | flow | cross-fragment |dλ2/dt| [a.u.] | cross-fragment |dΦ/dt| [a.u.] | spectator change of dλ2/dt (A block) [a.u.] | spectator change of dΦ/dt (A block) [a.u.] | |dλ2/dt| isolated [a.u.] | |dΦ/dt| isolated [a.u.] |
|---|---|---|---|---|---|---|
| pure|1|(X,Phi) no P_perp | 6.08e-15 | 2.18e-14 | 4.48e-13 | 1.59e-13 | 0.178 | 0.0262 |
| pure|1|(X,Phi)+T | 8.94e-06 | 0.0023 | 7.29e-06 | 0.00163 | 0.178 | 0.0257 |
| pure|1|(X,Phi) | 6.08e-15 | 0.0023 | 4.48e-13 | 0.00163 | 0.178 | 0.0257 |
| pure|1|F0+delta_H+T | 0.000163 | 0 | 0.000395 | 0 | 0.194 | 0 |
| pure|1|F0+delta_H | 0.00181 | 0 | 0.00128 | 0 | 0.195 | 0 |
| pure|1|F0+P | 0.00181 | 0 | 0.00128 | 0 | 0.195 | 0 |
| pure|0.5|(X,Phi) no P_perp | 0.000907 | 0.000197 | 0.000641 | 0.0056 | 0.185 | 0.0265 |
| pure|0.5|(X,Phi)+T | 8.18e-05 | 0.0025 | 0.000196 | 0.00552 | 0.185 | 0.0256 |
| pure|0.5|(X,Phi) | 0.000907 | 0.00214 | 0.000641 | 0.0055 | 0.185 | 0.0259 |
| pure|0.5|F0+delta_H+T | 0.000163 | 0 | 0.000395 | 0 | 0.194 | 0 |
| pure|0.5|F0+delta_H | 0.00181 | 0 | 0.00128 | 0 | 0.195 | 0 |
| pure|0.5|F0+P | 0.00181 | 0 | 0.00128 | 0 | 0.195 | 0 |
| mixed|1|(X,Phi) no P_perp | 9.41e-15 | 6.13e-15 | 3.32e-13 | 1.57e-13 | 0.0848 | 0.00927 |
| mixed|1|(X,Phi)+T | 9.26e-15 | 0.000825 | 3.31e-13 | 0.000583 | 0.0848 | 0.0091 |
| mixed|1|(X,Phi) | 9.41e-15 | 0.000825 | 3.32e-13 | 0.000583 | 0.0848 | 0.0091 |
| mixed|1|F0+delta_H+T | 0.000514 | 0 | 0.000363 | 0 | 0.0846 | 0 |
| mixed|1|F0+delta_H | 0.000514 | 0 | 0.000363 | 0 | 0.0846 | 0 |
| mixed|1|F0+P | 0.000514 | 0 | 0.000363 | 0 | 0.0846 | 0 |
| mixed|0.5|(X,Phi) no P_perp | 0.000257 | 0.000296 | 0.000182 | 0.00844 | 0.083 | 0.0257 |
| mixed|0.5|(X,Phi)+T | 0.000257 | 0.00196 | 0.000182 | 0.00834 | 0.083 | 0.0249 |
| mixed|0.5|(X,Phi) | 0.000257 | 0.00196 | 0.000182 | 0.00834 | 0.083 | 0.0249 |
| mixed|0.5|F0+delta_H+T | 0.000514 | 0 | 0.000363 | 0 | 0.0846 | 0 |
| mixed|0.5|F0+delta_H | 0.000514 | 0 | 0.000363 | 0 | 0.0846 | 0 |
| mixed|0.5|F0+P | 0.000514 | 0 | 0.000363 | 0 | 0.0846 | 0 |

'(X,Phi) no P_perp' omits the min-norm projection of the Φ rate: it isolates the lift and the λ4=0 Φ equation. Level L=1.

**Linear stability of the flows at the exact unkicked FCI states (Jacobian eigenvalues)**

| state | model | state dimension | static |dX/dt| [a.u.] | static |dΦ/dt| [a.u.] | max Re(eigenvalue) [1/a.u.] | e-folding time [a.u.] | growing modes [count] |
|---|---|---|---|---|---|---|---|
| Gibbs | (X,Phi) L=1 | 1568 | 6.72e-15 | 0.0177 | 0.0983 | 10.2 | 271 |
| Gibbs | F0+delta_H | 784 | 0.0266 | 0 | 0.00185 | 540 | 16 |
| ground | (X,Phi) L=1 | 1568 | 3.01e-15 | 0.0546 | 0.195 | 5.14 | 454 |
| ground | F0+delta_H | 784 | 0.0678 | 0 | 0.0755 | 13.2 | 79 |
| Gibbs | (X,Phi) L=1, lift rcond 0.03 | 1568 | 6.14e-15 | 0.0177 | 0.0405 | 24.7 | 251 |
| ground | (X,Phi) L=1, lift rcond 0.03 | 1568 | 2.03e-15 | 0.0546 | 0.126 | 7.91 | 442 |
| Gibbs | (X,Phi) L=2 | 2352 | 5.1e-15 | 0.0145 | 1.09 | 0.916 | 563 |
| ground | (X,Phi) L=2 | 2352 | 3.82e-15 | 0.0214 | 1.27 | 0.785 | 796 |
| Gibbs | (X,Phi) L=3 | 3136 | 5.84e-15 | 0.0128 | 0.722 | 1.38 | 815 |
| ground | (X,Phi) L=3 | 3136 | 4.04e-15 | 0.00771 | 1.4 | 0.715 | 1100 |
| Gibbs | (X,Phi) L=3, lift rcond 0.03 | 3136 | 9.43e-15 | 0.0161 | 0.081 | 12.3 | 785 |
| ground | (X,Phi) L=3, lift rcond 0.03 | 3136 | 3.89e-15 | 0.0119 | 0.146 | 6.86 | 1076 |

Jacobian by a 5-point stencil (exact for the quartic rate). Reversible flows have eigenvalues in ± pairs, so any real part is an instability.