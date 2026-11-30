# XR congruence and positivity for a truncated exponential parametrisation (2026-11-29)

Check: `tools/xr_expfamily.py`, `results/xr_expfamily_H4.log` (H4, STO-3G, M = 8, N = 4, exact in the 70-dimensional
sector; ranks k = 1 and k = 2; mixed states only, `ρ` full rank).

## Symbols
- `ρ = e^{−K}/Z`, `K` Hermitian. `V_k` = span of ≤ k-body operators on the N-electron sector.
- Truncated EOM: `dK/dt = P_k(−i[H,K])`, `P_k` a projector onto `V_k`. `E = (1 − P_k)(−i[H,K])` is the discarded
  remainder (Hermitian, (k+1)-body). `δE = E − Tr(ρE)`.
- `Ẽ = ∫_0^1 ρ^s δE ρ^{−s} ds` (non-Hermitian). In the eigenbasis of `K` (eigenvalues `k_a`):
  `Ẽ_ab = δE_ab (1 − e^{−(k_a−k_b)})/(k_a − k_b)`.
- Kubo–Mori metric at `ρ`: `(A;B) = ∫_0^1 Tr(ρ^s A† ρ^{1−s} B) ds`.
- Cone `c` with operator list `O^c_I`: D: `a_v a_p`; Q: `a_p† a_v†`; G: `a_q† a_p`. `X_c[I,J] = Tr(ρ O_I† O_J)`.

## Results (each verified to ≤ 1e-9 relative, the finite-difference accuracy, at k = 1 and k = 2)
**(A) Truncation is a non-Hermitian term in the generator.** Duhamel on `e^{−K}` gives
`dρ/dt = −i[H,ρ] + Ẽρ`, and `Ẽρ = ρẼ†`, so

    dρ/dt = Gρ + ρG†,     G = −iH + ½Ẽ        ⇒   ρ(t) = W ρ(0) W†,  dW/dt = G W.

Trace is conserved because `Tr(Ẽρ) = Tr(ρ δE) = 0`.

**(B) Every cone flows by XR congruence, with generators that are compressions of the one `G`.** With `ρ = RR†`,
`dR/dt = GR`, the Gram vectors are `ζ_I = O_I R`, and

    dX_c/dt = B_c + B_c†,   B_c[I,J] = Tr(ρ O_I† O_J G),   B_c = X_c X_c⁺ B_c,
    dX_c/dt = i(S_c† X_c − X_c S_c),   S_c = i X_c⁺ B_c.

Positivity of all cones at once is the statement that `S_D, S_Q, S_G` (and the rank-3 ones) are compressions of a
single Fock-space operator; it is not a condition on each `S_c` separately. `Γ_c = i(S_c − S_c†)` is indefinite
(eigenvalues ±0.3 to ±1.9 here): positivity does not need a sign on it.

**(C) With `P_k` Kubo–Mori-orthogonal at the current `ρ`, the truncation is invisible below rank k+1.**
`Tr(Ẽρ O) = (O; δE) = 0` for every `O ∈ V_k`. So: the rate of every ≤ k-body expectation value, hence of `γ_k` and of
every rank-k cone, is the exact rank-k EOM evaluated in the state `e^{−K}/Z`; `dE/dt = 0`; `dS/dt = Tr(ρ̇K) = 0`.
In RDM language the truncated-K theory is the rank-k EOM closed with `λ_{k+1} = λ_{k+1}^{ME}[γ_1..γ_k]`, the
(k+1)-cumulant of the maximum-entropy state — a cumulant closure, positive because that `γ_{k+1}` belongs to a state.
With the Hilbert–Schmidt projector none of this holds: `|Tr(Ẽρ O)|` up to 4e-3, `dE/dt = 1e-3`, `dS/dt = 1e-3`
(k = 2), and the cone rates differ from the Liouville rate by 8–9%.

## Not shown
- Tangency at a boundary: every state here is strictly interior, so `B_c = X_c X_c⁺ B_c` is trivially satisfied.
- Any affordable evaluation of `λ_{k+1}^{ME}`; accuracy of the poles; pure states (`K → ∞`).

## Condition ledger: maximum-entropy closures against the earlier ones (2026-11-29)

Definitions. **ME**: `γ_3` of the state maximising `S(ρ)` subject to the given `γ_1, γ_2` (`ρ = e^{−K}/Z`, `K` two-body;
equivalently the state closest in relative entropy to the maximally mixed state). **ME-incoherent** (working
definition, to be confirmed): `γ_3` of the state matching `γ_1, γ_2` that is closest in relative entropy to the set of
states diagonal in the eigenbasis of `H`; form `ρ = e^{−(K + D)}/Z` with `K` two-body and `D` any operator commuting with `H`.
Status tags: V = verified numerically, A = analytic argument only, ? = not tested.

| Condition | F0+P (λ3 = 0) | current multiplier | (X,Φ)+T | rank 3 (λ4 = 0) | ME | ME-incoherent |
|---|---|---|---|---|---|---|
| Positivity, mixed row | fails slowly (D −1e-3 by 69 a.u.) V | holds V | fails (D3 at 1 a.u., pair cones at 11) V | held 200 a.u. (4e-3) V | by construction, all cones, all ranks; A, rate-level V | by construction A |
| Positivity, pure row | fails (−5e-2) V | holds V | fails V | fails (diverges 106 a.u.) V | singular limit (K → ∞) | defined; ? |
| Contraction / f-sum rule M_1 | exact with P V | exact only for slaved start V | exact V | off 1e-3 without P V | exact (one state) A, V | exact A |
| Energy conserved | drift 2e-4 V | no (+0.13 Ha pure, 1e-3 mixed) V | yes V | drift 1.5e-3 V | yes V | yes A |
| Time reversal | yes V | no V | yes V | yes V | yes A | yes A |
| Entropy / spectrum of ρ | not defined | not defined | not defined | not defined | entropy conserved V | ? |
| Gibbs state is a fixed point | no (static rate 0.027) V | no | no (0.018) V | no | yes, exactly A | yes A |
| Every stationary state is a fixed point | no | no | no | no | only if its K is two-body | yes A |
| No growing modes at Gibbs | 16 modes, 0.002/a.u. V | ? | 271 modes, 0.098/a.u. V | ? (overdamped with bath) | yes: generator anti-Hermitian to 2e-15 at k=2 and k=3 V | ? |
| M_3 at Gibbs | 1.3e-2 V | 4.9e-3, R_4 broken V | 2.9e-4 V | 3.8e-4 with P V | k=2: M_1, M_3 equal to exact within the 3-decimal stick rounding (1.6e-4, 3.8e-4), M_5 off 9e-3; k=3: M_5 off 1e-4 V | ? |
| Extensivity | F0 yes; min-norm P no V | no | no V | yes without P | yes A | expected, unproven |
| Lipschitz | yes | yes (softplus) | yes V | yes | interior yes; κ diverges at cone boundary | same |
| Order-general | — | — | no small closed space V | — | yes; rank 1 = mean field V | yes A |
| Cost | M^6 | M^6 | M^8 V | M^8 V | exact: exponential; leading order est. M^6–M^7, underived | needs eigenbasis of H: exponential, no cheap route known |
| Poles vs FCI (Gibbs, 200 a.u. cosine) | 0.48 V | wrong (thermal runs) V | none (diverges) V | 0.85 V | k=2: 0.65 (main line 0.820 split into 0.930 + 0.788); k=3: 0.99 on 100 a.u. (rank 3 λ4=0: 0.96) V | ? |

## Propagating the maximum-entropy closure (2026-11-29)

`tools/me_propagate.py`, log `results/me_propagate_H4.log`. Equation: `dK/dt = P_k(−i[H,K])`, `K = −log ρ` restricted to
operators of body rank ≤ k on the N = 4 sector (dimension 784 for k = 2, 3136 for k = 3, 4900 full), `P_k` the
Kubo–Mori-orthogonal projector at the current `ρ = e^{−K}/Z`. Solved exactly (exponential cost): this tests the closure,
not an affordable evaluation of it. H4 trapezoid, kT = 0.5, kick `exp(−i 0.3 μ_x)` on the state, no bath, RK4 dt = 0.02.

Linear response at the FCI Gibbs state, sticks as frequency in Ha (strength); `M_n = Σ strength · frequency^n`, computed
from frequencies rounded to 3 decimals, so differences below ~4e-4 are not significant.

| | strongest lines | M_1 | M_3 | M_5 |
|---|---|---|---|---|
| exact | 0.820 (0.610) 0.446 (0.156) 0.544 (0.149) 0.954 (0.119) 0.901 (0.119) 0.625 (0.077) 0.439 (0.071) 0.803 (0.055) | 1.42329 | 0.99150 | 0.97830 |
| ME k = 2 | 0.930 (0.441) 0.788 (0.360) 0.509 (0.298) 0.754 (0.226) 0.465 (0.123) 0.403 (0.081) 0.867 (0.065) 0.579 (0.057) | 1.42345 | 0.99188 | 0.96925 |
| ME k = 3 | 0.818 (0.434) 0.828 (0.206) 0.450 (0.161) 0.545 (0.149) 0.810 (0.091) 0.959 (0.089) 0.622 (0.081) 0.441 (0.065) | 1.42333 | 0.99142 | 0.97819 |
| full space (check) | identical to exact | 1.42329 | 0.99150 | 0.97830 |

Generator anti-Hermitian in the Kubo–Mori metric to 6e-16 (k = 2), 2e-15 (k = 3): all poles real, no growing modes.

Propagation: dipole rms error against exact per window (a.u.), spectrum cosine (Hann, 8x padding, 0.1–1.5 Ha, as in
`tools/visible_report.py`), smallest eigenvalue of D/Q/G over the run. F0+P and rank 3 (`λ_4 = 0`) are the bath-free runs
of docs/VISIBLE-CUMULANT.md; their exact trace agrees with this one to 2e-13.

| | 0–5 | 0–25 | 25–50 | 50–100 | 100–200 | cos 100 | cos 200 | min D / Q / G | max energy drift (Ha) |
|---|---|---|---|---|---|---|---|---|---|
| exact signal rms / clearance | 0.329 | 0.188 | 0.135 | | 0.126 | | | 1.04e-2 / 1.77e-2 / 3.52e-2 | |
| F0+P | 0.0088 | 0.066 | 0.276 | 0.167 | 0.196 | 0.63 | 0.48 | see VISIBLE-CUMULANT | 2e-4 |
| rank 3, `λ_4 = 0` | 0.0021 | 0.025 | 0.131 | 0.184 | 0.214 | 0.96 | 0.85 | | 1.5e-3 |
| ME k = 2 | 0.0031 | 0.052 | 0.227 | 0.232 | 0.182 | 0.80 | 0.65 | 9.6e-3 / 1.60e-2 / 2.69e-2 | 1.3e-9 |
| ME k = 3 (100 a.u.) | 0.0001 | 0.0059 | 0.0165 | 0.049 | — | 0.99 | — | 1.04e-2 / 1.72e-2 / 3.52e-2 | 1.2e-9 |

Entropy drift 2.4e-9 (k = 2), 6.0e-10 (k = 3).

Reading. (i) Structure (real poles, positivity with the exact clearance, energy and entropy conservation) holds at two
adjacent ranks. (ii) Rank 2 is not accurate: the main line splits and the trace error exceeds the signal by 25–50 a.u.
(iii) Rank 3 is 8x more accurate than `λ_4 = 0` rank 3 at 25–50 a.u. (0.0165 vs 0.131) with identical state variables,
so the closure matters at rank 3. Not shown: pure/ground row (singular limit `K → ∞`), any affordable `λ_{k+1}^{ME}`,
the ME-incoherent variant, k = 3 beyond 100 a.u.
