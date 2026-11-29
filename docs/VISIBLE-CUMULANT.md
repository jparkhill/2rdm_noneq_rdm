# The visible part of the 3-cumulant as a dynamical variable, with a tangent-flow positivity term (2026-11-29)

Durian task `agt_6838725f99fe`. Scripts: `tools/visible_stage1.py`, `tools/visible_flow.py` (library),
`tools/visible_checks.py`, `tools/visible_sumrules.py`, `tools/visible_theta.py`, `tools/visible_extensivity.py`
(+ `tools/visible_systems.py`), `tools/visible_propagate.py`, `tools/visible_bench.py`, `tools/visible_report.py`.
Logs: `results/visible_*.log`, `results/vislogs/`. Report: `artifacts/agt_6838725f99fe/report/`.
System: H4 asymmetric trapezoid, STO-3G, `M = 8` spin orbitals, `N = 4`. No bath anywhere. Probe: the wavefunction
kick `exp(-i 0.3 μ_x)` applied to the FCI state; RDMs are taken afterwards. Two rows throughout: the FCI Gibbs state
at `kT = 0.5` (mixed, primary) and the FCI ground state (pure).

**Outcome in one paragraph.** Negative result for the spectrum, with one clean positive at short time. The rank-2 EOM carrying the visible 3-cumulant Φ = C_3[λ_3] (state (X, Φ_perp), λ_4 = 0, min-norm lift) plus the tangent-flow term does NOT improve the 200 a.u. dipole spectrum: started exactly from the kicked FCI Gibbs state (kT = 0.5) it diverges at t = 32.3 a.u. (ground state: t = 26.1 a.u.), so it has no 200 a.u. spectrum at all, while F0+P reaches 200 a.u. at Gibbs with spectrum cosine 0.48 and rank 3 with 0.85. The cause is a linear instability of the (X, Φ) flow itself: at the exact Gibbs state its Jacobian has 271 growing modes with largest rate 0.098/a.u. (F0+δ_H: 0.0019/a.u.), on top of a static spurious drift |dΦ/dt| = 0.018; Φ grows secularly and leaves the D/Q/G cones at t = 11.0 a.u. Carrying more Krylov levels (Φ_j = C_3 D_3^j λ_3) makes it worse (L = 2, 3 diverge at t = 7.2, 8.0 a.u.; growth rates 1.09, 0.72/a.u.), and Stage 1 explains why no small set closes: rank(C_3) = 773 of 784, rank(C_4) = 3112 of 3136, and the Krylov dimension climbs 773 → 1546 → 2309 → 2844 → 2999 → 3024 → 3024 of 3136 (k=3) and 3112 → 4865 → 4865 of 4900 (k=4). The tangent-flow term is reversible and conservative but does not hold positivity (with it the ground-state run still exits the cones at t = 1.5 a.u.; F0+δ_H+T at t = 1.0). What does work: the exact start of Φ makes the short-time response much better than F0+P -- the M_3 sum-rule error falls from 1.3e-02 to 2.9e-04 at Gibbs and from 8.7e-03 to 7.7e-04 at the ground state, R_1 stays exact (6e-07) and the even moments stay at fit noise, the 0-5 a.u. dipole error is 0.0050 vs 0.0088 (Gibbs) -- and energy, traces and time-reversal symmetry are exact to round-off / RK4 order. Cost: the reference implementation takes 0.023 s per evaluation at M=8 against 0.012 s for rank 3 (same GPU, same conditions) and has the same O(M^8) contractions, so the cost target is missed. Extensivity fails through the min-norm contraction projector shared with F0+P.

## 1. Symbols

- `γ_k[p1..pk; q1..qk] = ⟨a†_p1 … a†_pk a_qk … a_q1⟩` (no `1/k!`). `Tr_2 g` is `(Tr_2 g)[p,q] = Σ_s g[p,s,q,s]`;
  `γ_1 = Tr_2 γ_2 / (N−1)`.
- `X[(pv),(qw)] = 2 γ_2[p,v,q,w]` on sorted pairs `p<v`, `q<w`: a 28 × 28 Hermitian "pair matrix".
- `λ_2 = γ_2 − (γ_1[p,q] γ_1[v,w] − γ_1[p,w] γ_1[v,q])`; `λ_3`, `λ_4` are the MKNO cumulants.
  `sep_3(γ_1, λ_2)` is the MKNO expansion of `γ_3` without its `λ_3` term, `sep_4(γ_1, λ_2, λ_3)` that of `γ_4`
  without `λ_4`.
- Exact hierarchy: `dγ_{k−1}/dt = Drift_{k−1}[γ_{k−1}] + C_k[γ_k]`. `C_k` is the **linear map** made of the `γ_k`
  terms of the Wick list `qdiss.eom.wick.terms(k−1)` (8 terms for `C_3`, 12 for `C_4`); each term is `¼ V`
  contracted with `γ_k` over three indices. `Drift_3 ≡ D_3` is the exact, state-independent `γ_3 → dγ_3/dt` part
  (`D_3 = i[K_3, ·]`, docs/RANK3-PROPAGATION.md).
- `F0(X) = Drift_2[γ_2] + C_3[sep_3(γ_1, λ_2)]` in pair-matrix form: the rank-2 flow with `λ_3 = 0`.
- **`Φ = C_3[λ_3]`** (pair matrix): the only way `λ_3` enters the rank-2 equation. Exactly, `dX/dt = F0(X) + Φ`.
- Constraint functional `C` (fixed, `M² + 1` real rows) on a pair-matrix rate `F`:
  `C(F) = ( Tr_2 F / (2(N−1)) written as M² real numbers ,  Re⟨gradE, F⟩ )`, where `E = ⟨gradE, X⟩` is the energy
  `Σ h γ_1 + ¼ Σ V γ_2`. `C⁺` is its minimum-norm right inverse and `P_⊥ = 1 − C⁺C` the orthogonal projector on
  contraction-free, energy-free pair matrices.
- Cones: `D = X/2`, `Q` (two-hole), `G` (particle-hole, 64 × 64), each affine in `X`. `Ṗ(F)` is the (linear) rate of
  cone matrix `P` induced by a pair rate `F`; `adj_P` its Frobenius adjoint; `s_P = ¼, ¼, 1` for `D, Q, G`
  (`P_⊥ adj_P Ṗ = s_P` on `ker C`, checked to 1e-16).
- `Θ` (time reversal; `h`, `V`, `μ` real): `X → X*`, `t → −t`. Rates are odd: `F0(X*) = −F0(X)*`.

## 2. Stage 1: what the lower rank can see, and whether it closes

Spaces: Hermitian tensors antisymmetric in the upper and in the lower indices, packed on sorted tuples, i.e. real
vector spaces of dimension `C(M,k)²` (784, 3136, 4900 for `k = 2, 3, 4`), with coordinates orthonormal for the packed
Frobenius product. **Visible space** `Vis_k = range(C_k^T)`; **Krylov space** `K_n = span{(L^T)^j C_k^T, j ≤ n}` for a
generator `L` of `γ_k`. Generators: `k = 4`, the exact `−i[H, ·]` (`N = 4` so `γ_5 = 0` and packed `γ_4 ≅ ρ`, a
bijection built numerically with all singular values 1); `k = 3`, (a) the Jacobian `J_3` of the closed `λ_4 = 0`
rank-3 flow at the Gibbs `γ_3` (5-point stencil, exact for a quartic; two step sizes agree to 1e-15), (b) the bare
drift `D_3`. Tolerance: singular value > 1e-8 × largest (the counts are identical at 1e-5).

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

Tolerance for all ranks/dimensions: singular value > 1e-8 × largest. k=3 generators: J_3 = Jacobian of the closed λ4=0 rank-3 flow at the Gibbs γ3 (5-point stencil, exact for a quartic) and D_3 = bare exact drift. k=4: exact −i[H,·] (γ5=0 at N=4, γ4 ≅ ρ). Timings: complex128, CUDA graphs, best of several; the synthetic rows use random tensors as in docs/RANK3-PROPAGATION.md and exclude the O(M^6) F0 part.


Reading. (i) `C_3` has almost full row rank: every pair-matrix direction but 11 is driven by some `γ_3`, so `Φ` is a
full pair matrix and nothing smaller will do. (ii) The visible space does **not** close: each application of the
generator adds another full pair-matrix block (773 → 1546 → 2309) until ≥ 96% of the `γ_3` space is reached after
five iterations; for `k = 4` one iteration reaches 99.3% of `γ_4`. There is no small closed set of visible
variables at `M = 8`. (iii) What `Φ` alone determines of the exact cumulant is 50% (Gibbs) to 66% (ground) of
`|λ_3|²`. A finite chain `Φ_j = C_3 D_3^j λ_3`, `j < L`, is therefore a truncation, and the number of levels `L` is a
convergence parameter: `L = 4` is already 90% of rank 3 in dimension.

## 3. The equations propagated

State: `(X, Φ_⊥)`, two 28 × 28 Hermitian pair matrices, `Φ_⊥ ∈ ker C`.

    dX/dt   = F0(X) + δ_H(X) + Φ_⊥ + T(X; F0 + δ_H + Φ_⊥)
    δ_H(X)  = C⁺ ( exact γ_1 rate − Tr_2-part of F0 ,  −Re⟨gradE, F0⟩ )                    (algebraic)
    Φ_tot   = δ_H + Φ_⊥
    λ_3^vis = C_3⁺ Φ_tot = C_3^T (C_3 C_3^T)⁺ Φ_tot                                          (minimum-norm lift)
    dΦ_⊥/dt = P_⊥ C_3[ D_3[sep_3 + λ_3^vis] + C_4[sep_4(γ_1, λ_2, λ_3^vis)] − d sep_3/dt ]

`d sep_3/dt` is the product-rule derivative of `sep_3(γ_1, λ_2)` along the *actual* `dX/dt` (tangent term included).
The bracket is the exact rank-3 equation for `λ_3 = γ_3 − sep_3` with `γ_4 → sep_4` (MKNO route, `λ_4 = 0`),
evaluated at `λ_3 → λ_3^vis`; `C_3` maps it back to a pair matrix. Start: `Φ_⊥(0) = P_⊥ C_3[λ_3^exact]` from the FCI
state.

**Why `δ_H` and `Φ_⊥` (contraction consistency for t > 0).** By the contraction identity of docs/SUMRULES.md §2(B),
`C(Φ)` of the exact `Φ` depends only on `Tr_3 λ_3`, a known function of `(γ_1, λ_2)`; so the constrained part of `Φ`
is not a new degree of freedom. It is slaved, `C⁺C Φ = δ_H(X)` (checked to 3e-15 at four exact states), and only
the free part `Φ_⊥` is propagated, with its rate projected by `P_⊥`. Consequently, for all `t`, `Tr_2 dX/dt/(N−1)`
is the exact `γ_1` equation of motion evaluated at the current `γ_2` and `dE/dt = 0`; both hold to round-off in every
run (traces ≤ 3e-14, energy drift ≤ 6e-14 Ha over each run, up to its end). At `t = 0`, `F0 + δ_H + Φ_⊥` is the exact
`dγ_2/dt` (6e-15). `F0 + δ_H` alone is the F0+P of docs/SUMRULES.md with the energy row added.

**Approximations, all of them.** (1) `λ_4 = 0` in `γ_4`. (2) Inside the `Φ` equation `λ_3` is replaced by
`C_3⁺C_3 λ_3`: the hidden part `(1 − C_3⁺C_3) λ_3` and its back-action are dropped (one-level Mori–Zwanzig
projection with the memory and noise terms discarded; the projector is orthogonal in the packed Frobenius metric,
a modelling choice). (3) the tangent term `T` (§4), a deliberate modification of the rate near the cone boundary.
Nothing else: with exact `λ_3` and exact `γ_4` the same code reproduces the exact `dΦ/dt` of FCI to 1e-10 relative
(the finite-difference accuracy of the reference).

**Levels.** Because Stage 1 says one level cannot close, the library also carries `L` levels,
`Φ_j = C_3 D_3^j λ_3`, `j = 0 … L−1` (`Φ_0 = Φ`), with the lift `λ_3^vis = B⁺(Φ_tot, Φ_1, …)`,
`B = [C_3; C_3 D_3; …]` (blocks rescaled to the spectral norm of `C_3`, `rcond = 1e-8`), and
`dΦ_j/dt = C_3 D_3^j [dλ_3/dt]` with the same bracket. `rank B` = 773, 1546, 2309 for `L` = 1, 2, 3. `L = 1` is the
EOM asked for; `L = 2, 3` test convergence toward rank 3.

## 4. The tangent-flow positivity term

`g(x) = exp(−(x/ε)²)`, `ε = 1e-3` (smooth, even, `g(0) = 1`). For a cone matrix `P` with eigen-decomposition
`P = U x U†`, `g(P)^{1/2} = U exp(−x²/2ε²) U†`. One Gauss–Seidel sweep over `P ∈ (D, Q, G)`:

    F ← F − P_⊥ adj_P( g(P)^{1/2} Ṗ(F) g(P)^{1/2} ) / s_P

`T = F_final − F_initial` after 3 sweeps. So `Ṗ` is evaluated from the **current corrected rate inside each sweep** —
a truncated iteration toward the implicit solution, not an exact solve and not the bare rate alone. For a single
cone and a contraction-free rate one step gives `Ṗ → Ṗ − g^{1/2} Ṗ g^{1/2}`: the rate of an eigenvalue `x` becomes
`(1 − g(x))` times its bare rate, so `x = 0` cannot be crossed in finite time. With three cones and the projector
`P_⊥` the cancellation is partial (§7.4). `T ∈ ker C` by construction, so contraction and energy are untouched.
There is no extra variable, no relaxation time, and `T` is exactly zero when every eigenvalue is ≫ ε.

## 5. Screens and parity

- **Lipschitz.** The only inverses are `C⁺` and `B⁺`: pseudo-inverses of *fixed* operators (`h`, `V`, `N` only), no
  `γ_1`-dependent inverse and no denominator. `g(P)^{1/2}` is a smooth spectral function (Lipschitz constant ~1/ε).
  Finite-difference quotient `|rate(y + s d) − rate(y)|/|s d|`, `s = 1e-8 … 1e-2`, is 0.9–1.3 at all four states
  including the kicked ground state where `T` is active. **Pass.**
- **Perturbative limit.** The source of `Φ` is `C_3` of the connected `V`-dependent rank-3 rate; `Φ(0) = C_3[λ_3]`
  carries the coherent block. **Pass.**
- **Extensivity.** Tested at the rate level on product states of the direct sum H3 ⊕ (non-interacting
  two-spin-orbital, one-electron fragment) against isolated H3 (`tools/visible_extensivity.py`): **fails**, through
  the minimum-norm operators `δ_H` and `P_⊥`, which the F0+P baseline shares. Numbers in §7.6.
- **Θ parity.** `Φ_j → (−1)^{j+1} Φ_j*` (a rate-like object is odd; each `D_3` flips it). Then
  `dX/dt(Θy) = −(dX/dt(y))*` and `dΦ_j/dt(Θy) = (−1)^j (dΦ_j/dt(y))*` hold to ≤ 4e-15 for every flow, with and
  without `T`, at four states. The flow is reversible by construction; the numerical round trip is in §7.4.

## 6. Rate-level validation (ground truth: FCI `−i[H,ρ]`, `−[H,[H,ρ]]`)

`tools/visible_checks.py`, logs `results/visible_checks_H4_L{1,2,3}.log`. Engine identities at four exact states
(ground, Gibbs, each unkicked and kicked): `F0` equals the Wick rank-2 list with `sep_3` (≤ 5e-15); `F0 + Φ_exact`
equals the exact `dγ_2/dt` (≤ 6e-15); `δ_H = C⁺CΦ_exact` (≤ 3e-15); `Re⟨gradE, X⟩` is the energy (≤ 3e-14).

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


Reading. The exact start buys a real improvement in the second derivative of `X` (kicked Gibbs: error 0.017 against
0.051 for F0+P; kicked ground 0.053 against 0.117), and more levels converge toward the `λ_4 = 0` floor. But the
errors are almost entirely **static**: they are the same at the unkicked stationary states, where every exact rate
is zero. At the exact Gibbs state the `L = 1` model moves `Φ` at 0.019 a.u. although `|dΦ/dt|` of the kicked exact
state is only 0.011; `λ_4 = 0` alone accounts for 0.008 of it, the lift for the rest. The exact state is not a
fixed point of the model.

## 7. Results

### 7.1 Sum rules (protocol of `tools/sumrules.py`; every model recomputed under the same protocol)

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


Reading. `R_1` is exact to the fit resolution and `R_2`, `R_4` are at fit noise for every (X, Φ) variant, with and
without `T` (reversibility, §2(C) of docs/SUMRULES.md). The `M_3` error of the new EOM is 2.9e-4 at Gibbs against
1.3e-2 for F0+P under the same protocol (rank 3+P: 3.8e-4), and 7.7e-4 (with `T`; 3.3e-3 without) against 8.7e-3 at
the ground state. So one exact visible level gives rank-3+P quality at `R_3` — as derivative counting predicts, since
`d²X/dt²` at `t = 0` needs `dΦ/dt(0)`, which the model gets to within the static error. The recomputed F0+P ground
value is 8.7e-3 (long) / 1.0e-2 (short), not the 9.8e-3 quoted in the task. At the ground state `T` is active at
`t = 0` and moves `M_3` by O(1e-2) in either direction (F0+δ_H: 8.7e-3 → 1.9e-2 with `T`); it is not neutral there.

### 7.2 200 a.u. kicked propagations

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


Figures: `artifacts/agt_6838725f99fe/report/dipole_spectrum_Gibbs.png`, `dipole_spectrum_ground.png`,
`positivity_phi_growth.png`.

Reading.
- **The new EOM does not survive.** From the kicked Gibbs state `(X, Φ)+T` at `L = 1` diverges at `t = 32.3` a.u.;
  from the kicked ground state at 26.1. There is no 200 a.u. spectrum to compare. In the first 5 a.u. it is better
  than F0+P (dipole rms error 0.0050 against 0.0088 at Gibbs), by 25 a.u. it is worse (0.100 against 0.066).
- **Baselines from the same states.** At Gibbs F0+P runs 200 a.u. with spectrum cosine 0.48 and its strongest line at
  0.907 Ha against the exact 0.820; rank 3 has cosine 0.85 with its line at 0.801. From the ground state neither
  baseline reaches 200 a.u. without a positivity mechanism (F0+P stops at 133, rank 3 at 106); on the common 100 a.u.
  window the cosines are 0.79 and 0.88.
- **Exact Gibbs peaks** (bath-free, this protocol): 0.820, 0.444, 0.542, 0.632, 0.899 Ha. The values in the task
  statement belong to the weak-bath fixed point of STATE-2026-11-28.
- **More levels are worse**, not better: `L = 2` and `L = 3` diverge at 7.2 and 8.0 a.u. (Gibbs), 9.1 and 6.3
  (ground). The same blow-up time at `dt = 0.005` as at 0.02 (`results/vislogs/test_Gibbs_L2_dt005.log`) rules out
  RK4 stiffness.
- **Ablations.** Without `T` the Gibbs run diverges at 32.9 (with: 32.3): `T` is irrelevant there. Freezing the
  hidden part of the initial cumulant, `(1 − C_3⁺C_3)λ_3(0)`, delays it to 44.0. Truncating the pseudo-inverse at
  `rcond = 0.03` delays it to 81.6 (`L = 1`) and 71.9 (`L = 3`) but both are out of the cones by `t ≈ 31`.
- **Conservation is exact.** Trace errors ≤ 3e-14 and energy drift ≤ 7e-14 Ha in every (X, Φ) run, against a
  drift of 2e-4 Ha (Gibbs) for F0+P, which lacks the energy row.

### 7.3 Why it fails: the (X, Φ) flow is linearly unstable

`tools/visible_jacobian.py`: Jacobian of the rate (no `T`) at the exact unkicked state with exact `φ`, by a stencil
that is exact for the quartic rate.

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


Reading. F0+δ_H is nearly marginal at the Gibbs state (largest growth rate 0.002/a.u., e-folding 540 a.u.), which
is why F0+P runs 200 a.u. there, and unstable at the ground state (0.076/a.u.), which is why it dies at 133 a.u.
Adding `Φ` with its `λ_4 = 0`, visible-lift equation of motion raises the largest growth rate to 0.098/a.u. at Gibbs
(271 growing modes of 1568) and 0.195/a.u. at the ground state. More levels raise it to ~1/a.u.: the lift `B⁺`
divides by singular values down to 4.6e-3 (`L = 2`) and 4.7e-4 (`L = 3`) and the truncated chain feeds that
amplification back into itself. Truncating the pseudo-inverse lowers the rates (0.040 at `L = 1`, 0.081 at `L = 3`)
but does not remove them. The instability, not the static drift alone, sets the lifetime: the frozen-hidden
ablation removes most of the static lift error and gains only 12 a.u. Caveat: the exact state is not a fixed point
of the model, so these are local growth rates there, not a fixed-point analysis.

### 7.4 The tangent-flow term

- **Parity and reversibility: pass.** Round trip (10 a.u. forward, `Θ`, 10 a.u., `Θ`), RK4 `dt = 0.01 → 0.005`
  (`results/visible_theta_H4_L1.log`): ground, `(X,Φ)+T`: `|ΔX|/|X|` 1.5e-9 → 4.8e-11, `|Δφ|/|φ|` 5.5e-8 → 1.7e-9;
  Gibbs, `(X,Φ)+T`: 3.4e-10 → 1.1e-11 and 1.1e-8 → 3.5e-10; F0+δ_H+T (ground): 2.4e-11 → 7.5e-13; F0+P (ground):
  2.2e-11 → 7.0e-13. Every pair falls ~32× per halving: pure RK4 truncation, no parity defect and no stiffness
  sensitivity, in contrast to the momentum multiplier of docs/SUMRULES.md §6 (6.8e-3, dt-independent). The term is
  active in these runs (smallest cone eigenvalue −0.13 at `t = 10` at the ground state). The step sizes are coarser
  than the 0.004/0.002 suggested for the check; only `L = 1` was run.
- **Positivity: fail.** With `T`, the ground-state runs leave the cones as fast as without: first eigenvalue below
  −1e-3 at `t = 1.5` (`(X,Φ)+T`) and 1.0 (F0+δ_H+T), against 0.5 for F0+P; F0+δ_H+T diverges at 124.7 a.u. (F0+P:
  133.1). At the kicked ground state three sweeps reduce the soft null-block rates of F0+δ_H from
  3.2e-3 / 1.9e-3 / 7.0e-3 (D/Q/G) to 3.8e-4 / 2.9e-4 / 2.7e-3, and more sweeps do not help (for the `(X,Φ)` rate, 12 sweeps leave
  8.1e-5 / 6.2e-5 / 2.1e-4 against 9.4e-5 / 7.2e-5 / 1.8e-4 after 3): the `G` rate cannot be cancelled by a contraction-free, energy-free correction, because the
  null-block rate of `G` contains the `γ_1` rate, which the constraint fixes. Once an eigenvalue is past −ε the term
  switches off by construction (`g` is even) and nothing restores it.
- **Energy: pass** (drift ≤ 7e-14 Ha), unlike the momentum multiplier (+0.94 Ha / 50 a.u.).
- It is not harmless at an exact pure state: `ε = 1e-3` covers legitimately small eigenvalues (the kicked ground
  state has 14 eigenvalues of `D` below 5e-3), so `|T| = 7e-4` at `t = 0` where the rate is already exact.

### 7.5 Cost

**RHS cost: measured seconds per evaluation and M-scaling (H4/STO-3G, M=8, N=4; FCI Gibbs kT=0.5)**

| quantity | value [count or s] | reference [count or s] | note |
|---|---|---|---|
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


The Φ equation evaluates the rank-3 drift and collision cores on the `M⁶` tensor `sep_3 + λ_3^vis`: the same six
`O(M⁸)` contractions as the closed rank-3 flow, plus `C_3`, `C_3^T` (`O(M⁷)`) and a dense `C(M,2)² × C(M,2)²` matvec
for `(C_3C_3^T)⁺` (`O(M⁸)/16`). Measured: 0.017 s per evaluation at `M = 8` without `T` and 0.022–0.023 s with it,
against 0.012 s for rank 3 under identical conditions (the 0.044 s in STATE-2026-11-28 includes the bath); on
synthetic tensors the ratio to rank 3 is 1.26–1.41 at every `M` from 8 to 16 with the same effective exponent
(≈ 6 at `M = 14 → 16`, still rising toward 8). **The cost target is not met.** `C_3 D_3` on a generic `M⁶` tensor
is irreducibly `O(M⁸)` (a triangle contraction of `V`, `V`, `γ_3`); only a fully factorised evaluation using
`λ_3^vis = C_3^T(·)` could go below, and it was not built.

### 7.6 Extensivity (screen 2)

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


Reading. With additive, exact inputs the lift and the `λ_4 = 0` Φ equation are extensive to 1e-13 ("no P_perp"
rows). The minimum-norm operators are not: `P_⊥` puts 8e-4 of the Φ rate (9% of its norm) on cross-fragment
elements at the mixed product state, and `δ_H` does the same to the `λ_2` rate of F0+δ_H and F0+P (5e-4, and
1.8e-3 at the pure product state). A global min-norm contraction correction is a normalisation that does not know
about fragments; this defect predates this task and is inherited.

## 8. Conclusions

1. **Stage 1 is a no-go for a small visible space.** `rank C_3 = 773` of 784 and the Krylov space under the rank-3
   generator fills 96% of `γ_3` in five steps (`k = 4`: 99.3% in one). Tested at two adjacent ranks. Any finite
   number of pair-matrix variables is a truncation of a chain that only closes at the full rank.
2. **One exact visible level fixes the short-time response, not the spectrum.** `M_3` improves 44× at Gibbs and
   11× at the ground state over F0+P, to rank-3+P quality, with `M_1` exact and time reversal intact. The dipole is
   better than F0+P for about 5 a.u.
3. **The (X, Φ) flow is unstable** (growth rate 0.098/a.u. at the exact Gibbs state against 0.002 for F0+δ_H) and
   diverges at 32 a.u. (Gibbs) and 26 a.u. (ground). No 200 a.u. spectrum exists for it; **the goal of improving the
   poles is not met**, at either state. Extra levels and the tangent term do not rescue it.
4. **The tangent-flow term is the right symmetry class and the wrong mechanism.** It is first order, odd,
   reversible to RK4 accuracy and conservative, but it only suppresses motion inside `|x| ≲ ε`; it cannot cancel the
   `G` null-block rate under the contraction constraint and has no hold on an eigenvalue that has already crossed.
5. **Cost and extensivity targets are not met** (same `O(M⁸)` as rank 3, 1.3–1.8× its time; min-norm projector not
   extensive).

Open questions, in order of value: (a) is the instability a property of the projector metric (packed Frobenius) —
i.e. does a lift that is orthogonal in a metric for which the rank-3 generator is skew stay stable? `D_3` is skew
in the Frobenius metric, but the `γ_1 λ_3` collision part and the `sep` source are not; (b) the model's own fixed
point near the Gibbs state and its Jacobian there; (c) an extensive replacement for the min-norm contraction
correction, which both F0+P and this EOM need.


## 9. Addendum (interactive session, 2026-11-29): which constraint fails first

`tools/visible_constraint_timeline.py`, `results/visible_constraint_timeline_H4.log`. Run `(X,Φ)+T`, `L = 1`, RK4
dt = 0.01 from the kicked FCI Gibbs state. Every 0.5 a.u.: min eig of D/Q/G of `X` (the only cones `T` acts on) and
min eig of `Mat_3` on sorted triples (D3) of the 3-RDM the Φ equation runs on,
`γ_3^vis = sep_3(γ_1, λ_2) + B⁺(δ_H + Φ_⊥)`, which nothing constrains.

- t = 0: exact D3 clearance 1.8e-3; `γ_3^vis` 5.3e-5. The min-norm lift already removes 97% of the clearance (the
  hidden part of λ_3 carries it). Unkicked: exact γ_3 D3 ≥ 0, `γ_3^vis` ≥ 0 at Gibbs; at the ground state
  `γ_3^vis` is −7.7e-2 already at t = 0 (`sep_3` alone −1.3e-1) — `tools/visible_lift_d3.py` (full M³ matrix).
- `γ_3^vis` leaves D3 at t ≈ 1 a.u. and reaches −3.0e-2 at t = 5 and −5.9e-2 at t = 9.5, while every pair cone of
  `X` is still interior and *opening* (D 1.0e-2 → 2.0e-2 at t = 3.5).
- The first pair cone (Q) reaches the boundary at t ≈ 7; `T` then holds it at 1e-4–5e-4 for ~2.5 a.u. (it does act),
  until D falls through at t ≈ 9.5.

Reading: the failure starts in the Φ sector, ~6 a.u. before `X` touches any cone; the pair-level tangent term is not
the first thing to fail. Untested: whether constraining `γ_3^vis` (rank-3 cones D3/Q3/T1/T2, affine forms in
`tools/rank3_cones.py`) also removes the linear instability of §7.3, which exists at the exact state where
`γ_3^vis` is still (barely) inside D3.
