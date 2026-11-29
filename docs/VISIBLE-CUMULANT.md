# The visible part of the 3-cumulant as a dynamical variable, with a tangent-flow positivity term (2026-11-29)

Durian task `agt_6838725f99fe`. Scripts: `tools/visible_stage1.py`, `tools/visible_flow.py` (library),
`tools/visible_checks.py`, `tools/visible_sumrules.py`, `tools/visible_theta.py`, `tools/visible_extensivity.py`
(+ `tools/visible_systems.py`), `tools/visible_propagate.py`, `tools/visible_bench.py`, `tools/visible_report.py`.
Logs: `results/visible_*.log`, `results/vislogs/`. Report: `artifacts/agt_6838725f99fe/report/`.
System: H4 asymmetric trapezoid, STO-3G, `M = 8` spin orbitals, `N = 4`. No bath anywhere. Probe: the wavefunction
kick `exp(-i 0.3 μ_x)` applied to the FCI state; RDMs are taken afterwards. Two rows throughout: the FCI Gibbs state
at `kT = 0.5` (mixed, primary) and the FCI ground state (pure).

**Outcome in one paragraph.** RESULT_PARAGRAPH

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

STAGE1_TABLE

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
run (traces ≤ TRACE_MAX, energy drift ≤ EDRIFT_MAX over 200 a.u.). At `t = 0`, `F0 + δ_H + Φ_⊥` is the exact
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
`P_⊥` the cancellation is partial (§7). `T ∈ ker C` by construction, so contraction and energy are untouched.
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
  the minimum-norm operators `δ_H` and `P_⊥`, which the F0+P baseline shares. Numbers in §8.
- **Θ parity.** `Φ_j → (−1)^{j+1} Φ_j*` (a rate-like object is odd; each `D_3` flips it). Then
  `dX/dt(Θy) = −(dX/dt(y))*` and `dΦ_j/dt(Θy) = (−1)^j (dΦ_j/dt(y))*` hold to ≤ 4e-15 for every flow, with and
  without `T`, at four states. The flow is reversible by construction; the numerical round trip is in §7.

REST_OF_DOC
