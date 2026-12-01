# Maximum-entropy closure: what it is, where it comes from, and what a perturbative version must keep (2026-11-30)

Companion to `docs/XR-EXPFAMILY.md` (derivation, exact propagation, condition ledger). This note records the discussion
after the exact propagation: caveats on that test, provenance, relation to `λ_3 = 0`, and the stability criterion that a
perturbative recipe for `λ_3^{ME}` must satisfy, with a numerical test at ranks 2 and 3.

## 1. What the "ME propagation" actually computed

- State variable: `K = −log ρ`, a 70×70 matrix on the N = 4 sector of H4/STO-3G (M = 8 spin orbitals, C(8,4) = 70
  determinants), confined to the span `V_k` of rank-≤k operators restricted to the sector.
- `dim V_2 = C(8,2)² = 784` (16% of the 70² = 4900 operator space), `dim V_3 = C(8,3)² = 3136` (64%).
- Per right-hand side: diagonalise `K`; form `T = −i[H,K]`; build the Kubo–Mori Gram matrix
  `g_IJ = Σ_ab w_ab (B_I)*_ab (B_J)_ab`, `w_ab = (p_b − p_a)/(k_a − k_b)`, `w_aa = p_a`; solve `g c = (B;T)`; `dK/dt = Σ c_I B_I`.
- The maximum-entropy state is never solved for from `γ_2`: `K(0) = β U H U†` with `U = exp(−i 0.3 μ_x)` one-body is
  exactly two-body, so the kicked Gibbs state is already in the family.
- Cost is that of exact dynamics. It is a test of the closure, not a method. Sidestepped: the forward map
  `K → γ_1, γ_2, γ_3` (a thermal problem for a two-body "Hamiltonian", FCI-hard) and the inverse map `γ_2 → K`
  (convex minimisation of `log Z(K) + Tr(K γ)`, Hessian `g`).
- Caveats on the reported accuracy: (i) rank 3 keeps 64% of the operator space, so its closeness to exact is weak
  evidence of convergence; a larger system is needed. (ii) Poles were compared as sticks sorted by strength, not matched
  mode by mode. A proper matching (overlap with exact transition operators `|a><b|` in the Kubo–Mori metric) is not done.

## 2. Provenance

Not new. Jaynes (1957) maximum-entropy states; Robertson, Phys. Rev. 144, 151 (1966), exact equations of motion built on
a generalized canonical density operator of the present values of chosen observables; Kawasaki and Gunton, Phys. Rev. A 8
(1973), time-dependent projector; Zubarev's nonequilibrium statistical operator; Balian, Alhassid and Reinhardt,
Phys. Rep. 131, 1 (1986), entropy-Hessian geometry and hierarchies of relevant observables. What was propagated here is
Robertson's equation with the memory integral dropped (recalled, not checked against the original text). The memory
integral is the only source of dissipation and of pole shifts beyond the instantaneous closure. Classical analogue:
maximum-entropy moment closures in kinetic theory. One literature search (2026-11-29) found no paper closing the
fermionic 2-RDM equation with the three-body cumulant of a two-body exponential state; time-dependent 2-RDM work
(Lackner et al. arXiv:1411.0495; Tohyama–Schuck arXiv:1904.06780) uses cumulant reconstructions. That search is not a
review; the nuclear-physics literature after Balian was not checked.

## 3. Relation to `λ_3 = 0`

Same form: the exact rank-2 equation with `λ_3` replaced by a function of `γ_1, γ_2`; zero versus `λ_3^{ME}[γ_1,γ_2]`.
Differences: (a) `λ_3 = 0` truncates the logarithm of the moment generating function, ME truncates the logarithm of the
state; they coincide at rank 1 (mean field) and separate from rank 2. (b) The ME set consists of reduced density
matrices of actual states; `(γ_1, γ_2, λ_3 = 0)` generally belongs to no state. (c) ME is the closure whose truncation
error is Kubo–Mori-orthogonal to the retained operators.

## 4. Which structural fact gives which property

Retained operators `O_I` (rank ≤ k), `γ_I = <O_I>`, `H = Σ_J h_J O_J`. Any rank-k closure reads

    dγ_I/dt = Σ_J Π_IJ h_J,   Π_IJ = −i <[O_I, O_J]>   (rank-(k+1) part evaluated with the reconstruction).

`Π` is antisymmetric for any Hermitian reconstruction. ME adds an entropy `S(γ)` with gradient `κ` (coefficients of `K`)
and `Σ_J Π_IJ κ_J = −i<[O_I,K]> = 0` because `ρ` commutes with `K` (`S` is a Casimir of the bracket).

| Property | Needs | Order-n series for `λ_{k+1}[γ]` |
|---|---|---|
| Energy conservation, time reversal | `Π` antisymmetric; `γ_{k+1}` Hermitian, contraction-consistent | exact if consistency kept |
| Contraction consistency, f-sum rule | `γ_{k+1}` traces to `γ_k` | to order n unless derived from a generating function |
| Extensivity | connected terms only | every order (linked cluster) |
| Gibbs fixed point, real poles | `Π κ = 0`, `κ = ∇S~`, `S~` concave | to order n |
| Positivity | `γ` from a positive operator | to order n |

Energy–Casimir argument: at Gibbs `h = Tκ`, so the linearised generator is
`J = Π_0 g^{-1}` with `Π_0 = −iT Tr(ρ_0 [B_I†, B_J])` anti-Hermitian and `g^{-1}` Hermitian positive; such a product has a
purely imaginary spectrum. `λ_3 = 0` is the order-zero member; its 16 modes growing at 0.002/a.u. are consistent with
the order-one residual (not separately verified).

Routes to keep stability exactly in a truncated theory (analytic, untested):
- Take `κ` as the variable, choose a truncated connected `Φ~(κ) ≈ log Z`, define `γ~_1, γ~_2, γ~_3` as its derivatives
  (the last via a three-body source). Symmetric Hessian and contraction consistency follow (Baym–Kadanoff logic).
  `Π κ = 0` follows if `Φ~` is invariant under `K → U K U†` for two-body generators. A power series in the whole `K`
  has this at every order but `|K| ≈ 61` here; expanding about the one-body part keeps it only for orbital rotations.
- `<[O_I, K]> = 0` is linear and underdetermined in `γ_3` (784 conditions, 3136 unknowns on the sector); it could be
  imposed as a correction like `δ_hard`, but a min-norm correction fails extensivity.
- Positivity cannot be kept at finite order with extensivity (only the full exponential has both); same trade as
  coupled cluster and the variational bound. With the Casimir structure intact `E − T S~` is conserved and minimal at
  equilibrium, so trajectories stay on a bounded level set, which lies inside the cone when the clearance is large.

## 5. Numerical test of the criterion (`tools/me_casimir_test.py`, `results/me_casimir_test_H4.log`)

Linearisation at the FCI Gibbs state, kT = 0.5. `Lift : δγ → δσ` is the closure's reconstruction of the many-body
operator; `J = A·Lift`, `A_I(σ) = −i Tr(B_I† [H,σ])`; `Lift_ME = Ω B g^{-1}` (`Ω` Kubo–Mori superoperator). All
perturbations are contraction-consistent and Hermiticity-preserving.
(1) generic: `Lift_ME + E`, `E = P_⊥ R B`, `R` random, `ε = |E|/|P_⊥ Lift_ME|`.
(2a) `J = Π_0 (g^{-1} + ε |g^{-1}| Sym)`, `Sym` random Hermitian: a different entropy Hessian.
(2b) `Π_0` built from `ρ_0 + τ`, `τ` Hermitian, invisible to rank k, `Tr(τ [B_I†, H]) = 0`; `ε = |τ|/|P_⊥ ρ_0|`.

Rank 2 (784 operators). Checks: `|J_ME − Π_0 g^{-1}|/|J_ME|` 1.3e-15; `Π_0` anti-Hermitian to 1.8e-16.

| perturbation | ε | max growth rate /a.u. | growing modes |
|---|---|---|---|
| none | 0 | 8e-14 | 0 |
| (1) generic | 1e-3 / 1e-2 / 1e-1 | 4.7e-5 / 4.7e-4 / 4.6e-3 (two seeds agree) | 381–397 of 784 |
| (2a) Hessian still positive | 1e-3, 1e-2 | 4e-14 | 0 |
| (2a) Hessian indefinite | 1e-1 / 1 | 0.84 / 10.6 | 102 / 324 |
| (2b) moment at Gibbs changed (`|ΔΠ|/|Π_0|` 2e-3 … 0.2) | 1e-2 / 1e-1 / 1 | < 4e-14 | 0 |

In the 2b rows `ρ_0 + τ` has a negative eigenvalue (−4.6e-4 at ε = 0.1, −1.3e-2 at ε = 1) and there are still no growing
modes: positivity of the state is not needed for linear stability. Admissible `τ` space has dimension 3403.

Rank 3 (3136 operators). Checks 3.9e-15, 2.6e-16; unperturbed max growth 2.7e-14.
(1) generic: 5.2e-5 / 5.6e-4 / 5.6e-3 at ε = 1e-3 / 1e-2 / 1e-1 (seed 1: 5.3e-5 / 5.3e-4 / 5.4e-3), 1523–1570 of 3136
growing. (2a), (2b) at rank 3: see the log (run still in progress when this note was first committed).

Reading. Generic errors in the closure's response destabilise about half the modes at once, growth linear in the
error, about 0.05/a.u. per unit relative error at both ranks; no tolerance threshold. The stable class is wide: any
Hermitian moment at Gibbs that keeps Gibbs stationary, and any positive Hessian. An indefinite Hessian is far worse than
a generic error. Limits: linear test at one state; random dense perturbations, not the structured errors of a truncated
series; the stable rows are essentially a matrix theorem and confirm algebra and code.

Design target for the MKNO derivation: derive an approximate connected `log Z` (response is a Hessian by construction),
check its convexity, and check `Π κ = 0`; do not expand `λ_3` directly.

## 6. Casimir-projected closure with a parameter-free entropy (2026-11-30 / 12-01)

Full account with derivations, cost and positivity analysis: `docs/report-casimir/report.pdf` (source `report.tex`).
Short record:

- Rank-3 rows of the section-5 test are complete (`results/me_casimir_test_H4.log`): (2a) changed-but-concave Hessian,
  0 growing modes at ε = 1e-3, 1e-2 (743 and 1383 at ε = 0.1, 1, where the Hessian is no longer definite); (2b) changed
  Gibbs moment, admissible dimension 27, 0 growing modes.
- Closure: variables `v` = rank-≤2 expectation values (784); model entropy `S~(v)`, `K~ = Σ κ_I B_I`, `κ = ∇S~`;
  rank-3 content `y` (2352 coordinates) = minimum-norm solution of `M_K y = −r` ("densities stationary under `K~`");
  EOM is the exact rank-2 equation with that rank-3 content. `E` and `S~` conserved exactly.
- Solvability forces `S~` to be invariant under one-body unitaries (rank `M_K` = 713 of 784; 64 of the 71 null
  directions are one-body). A non-invariant quadratic entropy fails (`results/casimir_closure_noninvariant_H4.log`).
- Parameter-free entropy: `S~ = S_1(γ_1) − ½ Σ_{k<l,m<n} |λ'_{kl,mn}|²/w`, natural-orbital basis,
  `w = (B−A)/(ln B − ln A)`, `A = n_k n_l n̄_m n̄_n`, `B = n̄_k n̄_l n_m n_n` (Kubo–Mori variance of the pair operator in
  the Gaussian state). The fitted-`a` variant (`tools/casimir_closure_inv.py`) was a mechanism test only.
- 200 a.u. from the kicked model thermal state, kT = 0.5 (`results/casimir_closure_pt2_k{0.3,0.05}_H4.log`):
  energy drift 2.7e-15; `S~` drift 1.5e-8 / 2.3e-10; displacement never exceeds its initial value (0.0649 / 0.0110);
  min eig D/Q/G −2.07e-3 / 9.2e-3 / 4.28e-2 (kick 0.3) and 9.45e-3 / 1.79e-2 / 4.90e-2 (kick 0.05), exact clearance
  1.04e-2 / 1.77e-2 / 3.52e-2.
- Accuracy is poor: spectrum cosine 0.45 (kick 0.3) and 0.33 (kick 0.05); linear-regime main line 0.742 vs 0.820 Ha;
  at kick 0.3 the closure's spectrum is a different, evenly spaced set of lines (0.255, 0.483, 0.707, 0.930), i.e. a
  spurious amplitude dependence. Model stationary state is 0.102 Ha above exact Gibbs and the exact Gibbs state is not
  a fixed point.
- Not done: tensor implementation (cost M^7 per inner iteration is an estimate), fixed-shift Lipschitz form of the
  inner solve, extensivity of the minimum-norm solve, rank-3 entropy model, mode-by-mode pole matching.
