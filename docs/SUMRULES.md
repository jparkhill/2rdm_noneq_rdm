# Short-time sum rules of the cumulant closures (2026-11-28)

Scripts: `tools/sumrules.py` (log `results/sumrules_H4.log`, data `results/sumrules_H4.npy`),
`tools/sumrules_contraction_identity.py` (the identity in section 2). Test system H4 trapezoid, STO-3G,
`M = 8`, `N = 4`; the contraction coefficient was also checked on H3 (`N = 3`). No bath anywhere.

## 1. Definitions

- `γ_k[p1..pk; q1..qk] = ⟨a†_{p1}..a†_{pk} a_{qk}..a_{q1}⟩` (no 1/k!), so `Tr_k γ_k = (N−k+1) γ_{k−1}`, where
  `Tr_k` sums the last upper index against the last lower index. `c^m` is `m` such partial traces.
- `λ_k` is the MKNO k-cumulant; `γ_{k+1}^rec` is the reconstruction from `γ_1, λ_2, …, λ_k` with `λ_{k+1} = 0`,
  so at an exact state `γ_{k+1}^rec = γ_{k+1} − λ_{k+1}`.
- `EOM_j(γ_j, γ_{j+1})` is the exact Hamiltonian equation of motion of `γ_j`; it is linear in both arguments.
- Rank-k closure: propagate `γ_k` by `EOM_k(γ_k, γ_{k+1}^rec(γ_k))`; lower RDMs are defined by contraction.
- Probe: wavefunction kick `U = exp(−iκ μ_x)`, `μ_x` the one-body dipole. Linear response
  `r(t) = ∂⟨μ_x⟩(t)/∂κ |_{κ=0}`, and the short-time moments `R_n = d^n r/dt^n |_{t=0}`.
  Exact: `R_n = −i^{n+1} Tr(ρ [ad_H^n μ, μ])`, `ad_H X = [H, X]`. For a stationary `ρ` with weights `w_a`,
  `R_{2m} = 0` and `R_{2m+1} = 2(−1)^{m+1} Σ_{a<b} (w_a − w_b) ω_{ba}^{2m+1} |μ_{ab}|²`, i.e. the odd spectral
  moments `M_1` (finite-basis f-sum / TRK rule), `M_3`, `M_5`.

## 2. Analytic results

**(A) Derivative counting.** `d^n γ_1/dt^n` at `t = 0` needs `γ_1 … γ_{n+1}`. A closure started from exact
`γ_k` therefore reproduces `R_n` for `n ≤ k − 1` — *provided its contracted dynamics is the exact lower EOM*.
`R_k` is the first moment that sees the truncation, linearly in the kick-induced `δλ_{k+1}`.

**(B) Contraction identity (exact, checked to 1e-15).** A rank-k closure with lower RDMs by contraction does
*not* drive `γ_j` (`j < k`) with the propagated `γ_{j+1}`. It drives it with the exact `EOM_j` evaluated at

    γ_{j+1}^eff = γ_{j+1} + s_{kj} ( c^{k−j} γ_{k+1}^rec / [(N−k)(N−k+1)···(N−j−1)] − γ_{j+1} ),   s_{kj} = (N−k)/(N−j).

At an exact state the bracket is `−c^{k−j} λ_{k+1} / [...]`. Checked: rank 2 → `γ_1` (`s = 2/3` at N=4, `1/2`
at N=3), rank 3 → `γ_2` (`s = 1/2`), rank 3 → `γ_1` (`s = 1/3`); residuals 1e-15 at ground and Gibbs states.
So the order-general condition behind every low sum rule is **partial-trace consistency of the reconstruction**:
`c^m λ_{k+1}^model = c^m λ_{k+1}^exact` (a known function of lower cumulants) for `m = 1 … k`. `λ_{k+1} = 0`
violates it: at the H4 ground state `|Tr λ_3| = 0.175`, `|Tr λ_4| = 0.103`, `|Tr Tr λ_4| = 0.068`.
Consequence: without a contraction projection, both closures break the f-sum rule `R_1`.

**(C) Time reversal.** If the closure is reversible and covariant under complex conjugation, and the initial
state is real (time-reversal invariant), then `μ_κ(t) = μ_{−κ}(−t)`, so `r(t)` is odd in `t` and every even
`R_{2m}` vanishes, whatever the truncation. Rank 2's leading truncation error sits at `R_2` and is therefore
invisible for real states; its first visible error is at `R_3`. A dissipative piece (the δ relaxation with
time constant τ, the barrier) breaks this and gives `R_2 ≠ 0`.

**(D) Net hierarchy for real states (odd moments).** With contraction projection: rank 2 and rank 3 both get
`M_1` exactly and both miss `M_3`; rank 4 is the first to get `M_3`. Rank 3 buys a *smaller* `M_3` error, not
a new sum rule: its `R_3` error is the static `δλ_4` term only, while rank 2's also contains the missing
response `dλ_3/dt` (the same quantity as the "missing fraction" of the thermal pole diagnosis).

## 3. Numerical confirmation (H4, from exact states)

Closures propagated from the exact RDMs of the ±κ kicked state (κ = 1e-3), RK4 dt = 2e-3 over 0.4 a.u.,
`R_n` from a degree-10 polynomial fit. The fit reproduces the exact commutator values to 3e-6 (n=1,3) and
0.3–0.4% (n=5). Variants: **F0** = rank-2 λ_3 = 0 flow; **F0+P** = F0 plus instantaneous min-norm contraction
correction; **run** = the flow used in the propagation runs (δ starts at 0, relaxes toward the correction with
τ = 0.5, D/Q/G barrier on); **rank 3** = λ_4 = 0 flow as run; **rank 3+P** = with contraction projection.

Relative error of odd moments; even moments are absolute (exact 0; fit noise ≤ 1e-4):

| Ground state (pure) | R_1 (M_1) | R_2 | R_3 (M_3) | R_4 | R_5 (M_5) |
|---|---|---|---|---|---|
| rank 2 F0 | 4.7e-3 | 7e-9 | 1.4e-2 | 4e-5 | 6.1e-2 |
| rank 2 F0+P | **5e-7** | 5e-9 | 8.7e-3 | 2e-5 | 6.5e-2 |
| rank 2 run | 4.4e-3 | **−1.4e-2** | 5.5 | −1.2e2 | 5e3 |
| rank 3 | 1.3e-3 | 9e-9 | 9.9e-3 | 5e-5 | 2.1e-2 |
| rank 3+P | **5e-7** | 6e-9 | **1.9e-4** | 2e-5 | 7e-3 |

| Gibbs kT = 0.5 (mixed) | R_1 (M_1) | R_2 | R_3 (M_3) | R_4 | R_5 (M_5) |
|---|---|---|---|---|---|
| rank 2 F0 | 1.2e-3 | 3e-9 | 3.9e-3 | 2e-5 | 1.9e-3 |
| rank 2 F0+P | **4e-7** | 1e-9 | 1.3e-2 | 4e-6 | 2.0e-2 |
| rank 2 run | 1.2e-3 | **3.3e-3** | 1.1e-2 | −5e-3 | 1.0e-2 |
| rank 3 | 9.7e-4 | 8e-10 | 4.3e-3 | 8e-6 | 3.4e-2 |
| rank 3+P | **4e-7** | 1e-9 | **3.8e-4** | 5e-6 | 1.6e-2 |

R_5 errors below ~0.4% are at the fit's resolution.

Engine checks at the kicked (κ = 0.3) exact state: projected closures reproduce the exact `γ_1` rate (rank 2,
rank 3) and `γ_2` rate (rank 3) to 1e-14; unprojected ones miss them by exactly the identity (B).

All five predictions hold: (A) projection makes `R_1` exact at both ranks and `R_2` exact at rank 3; (B) without
it `R_1` fails by the stated contraction term; (C) every reversible variant has `R_2 = R_4 = 0` to fit noise,
and the dissipative "run" variant does not; (D) rank 3+P still misses `M_3`, but 20–45× less than rank 2.

## 4. Readings

- The rank-2 closure as run satisfies the f-sum rule only after δ has relaxed (time τ); at `t = 0` it does not.
  At a pure state its barrier is singular (D/Q/G eigenvalues at zero), so its higher moments are meaningless
  there.
- Low moments are not where the rank-2 thermal poles fail: rank-2 M_1 and M_3 are right to ~1%, yet its
  dominant thermal line is 0.1 Ha off. The sum rules fix strength-weighted averages, not line positions.
- Order-general conditions found: (i) partial-trace consistency of the reconstructed `γ_{k+1}` at every level
  (equivalently, of `λ_{k+1}`); (ii) reversibility + conjugation covariance of the closed flow.
  Both are testable at two adjacent ranks and were tested at ranks 2 and 3.
- Open: impose (i) in the reconstruction itself (a λ_{k+1} built from lower cumulants with the exact partial
  traces, an MKNO-admissible object) instead of as a rate projection, and check its poles.

## 5. Our rank-2 EOM with the positivity multiplier (no bath)

Scripts `tools/sumrules_penalty.py` (log `results/sumrules_penalty_H4.log`) and `tools/sumrules_penalty_short.py`
(log `results/sumrules_penalty_short_H4.log`). Equation (Thermal.rhs, bath strength 0), state `(X = 2γ_2, δ)`:

    dX/dt = F0(X) + δ,        dδ/dt = ( −(δ − δ_hard(X)) − f_⊥(X) ) / τ,      τ = 0.5

`δ_hard(X)` is the min-norm pair matrix making `Tr_2(F0 + δ_hard)/(N−1)` the exact `γ_1` EOM; `f_⊥` is the softplus
barrier force on the D, Q, G eigenvalues (κ_neg = 1e4, width ε = 1e-3) with its contraction component removed, so
`Tr_2 f_⊥ = 0` identically. The EOM does not fix `δ(0)`; three choices: `δ(0) = 0`; "rot" = `δ_hard` of the
unkicked exact state rotated with the kick (the runs' protocol); "slaved" = `δ_hard` of each kicked state.

**Analytic.**
- `R_1 = Tr μ Tr_2(F0 + δ(0))/(N−1)`: exact iff `Tr_2 δ(0) = Tr_2 δ_hard(X(0))` (slaved start). Rotating δ with
  the kick cannot help: its first-order change `i[μ, ·]` contributes `Tr μ [μ, ·] = 0`.
- `R_2` contains `Tr_2 dδ/dt = Tr_2(δ_hard − δ)/τ` (the barrier drops out because `Tr_2 f_⊥ = 0`): zero for a
  slaved start, otherwise nonzero — the relaxation breaks time reversal at `R_2`.
- The barrier first reaches `⟨μ⟩` at `R_3`, through `X'' ∋ f_⊥/τ` fed back into `Tr_2 F0`. At a pure state D, Q, G
  have zero eigenvalues, where the force is `≈ κ_neg ε ln 2` per zero mode: large. In a mixed state it vanishes.
- Even for a slaved start the relaxation breaks time reversal at `R_4`.

**Numerical** (relative errors for odd n; even n absolute, exact 0). Ground state from the 0.02 a.u. window
(R_1, R_2 reliable; R_3 good to ~2%); Gibbs from the 0.4 a.u. window (barrier inactive there: |dδ/dt| = 2e-8).

| Ground state (pure; exact min eig D/Q/G 2e-7 / 3e-7 / 2e-17) | R_1 | R_2 | R_3 |
|---|---|---|---|
| δ(0) = 0, barrier on | 4.7e-3 | 3.7e-3 | 1.1 |
| δ(0) = 0, barrier off | 4.7e-3 | 3.7e-3 | 3e-3 |
| slaved, barrier on | 3e-7 | 4e-6 | 1.2 |
| slaved, barrier off | 3e-7 | 1e-7 | 1.3e-2 |

| Gibbs kT = 0.5 (mixed; barrier on) | R_1 | R_2 | R_3 | R_4 | R_5 |
|---|---|---|---|---|---|
| δ(0) = 0 | 1.2e-3 | 3.3e-3 | 1.05e-2 | −5e-3 | 9e-3 |
| rot | 1.2e-3 | 3.3e-3 | 1.07e-2 | −5e-3 | 9e-3 |
| slaved | 6e-7 | 1e-9 | 4.9e-3 | −1.6e-2 | 3.4e-2 |

Barrier on and off agree at Gibbs to all digits shown. All four analytic statements hold. The long-window fit
with the barrier on at the ground state (in the first log) overstates R_3 (5.5) because R_5 ~ 4e3 contaminates it;
the short window gives 1.1–1.2.

**Readings.** With a slaved start our EOM satisfies the f-sum rule and has `R_2 = 0`; the runs' protocol ("rot",
δ from the fixed point rotated with the kick) does not, by 1e-3. At an exact pure state the barrier doubles `M_3`
(the ground state sits on the cone boundaries), so short-time response from a pure state is dominated by the
penalty, not the physics. In the mixed state the penalty is inert and the multiplier's relaxation is the only
departure from the λ_3 = 0 + contraction-projection flow.

## 6. A time-reversal-invariant multiplier (`tools/tr_multiplier.py`, 2026-11-29)

**Parity rule.** Θ: `X → X*`, `t → −t` (h, V, μ real). `F0(X*) = −F0(X)*` (odd). For an extended state `(X, p)`
with `Θp = −p*`, the flow `X' = A(X) + p`, `p' = B(X)` is reversible iff `A` is odd (built linearly from the rate)
and `B` is even (e.g. a potential gradient). The current multiplier fails twice: the friction `−δ/τ` and the
relaxation of `δ` toward the odd `δ_hard(X)` are both wrong-parity.

**TR multiplier.** `X' = F0(X) + δ_hard(X) + p`, `p' = −f_⊥(X)/m`, `p(0) = 0`, `m = 0.5`. `δ_hard` (odd, min-norm
contraction fix) is algebraic; `f_⊥` is the contraction-free part of `∇φ`, `φ = (κ/2) Σ_{P∈D,Q,G} Σ_i min(x_i(P),0)²`,
`κ = 1e4`, `x_i(P)` the eigenvalues of `P`. One-sided: zero force while every eigenvalue is ≥ 0. No friction.

**Sum rules** (same protocol as section 5): identical to F0+P (no positivity term) — ground `R_1` 3.4e-7,
`R_2` 2e-7, `R_3` 8.4e-3 (current: 1.15); Gibbs identical to F0+P to all digits (`R_4` −1.5e-5; current −1.6e-2).

**Propagation, 50 a.u. from the 0.3-kicked state, RK4 dt = 0.01** (dipole rms error vs exact; exact oscillation rms
0.107 ground, 0.161 Gibbs):

| | min eig D/Q/G over run | dipole rms err | E drift (Ha) | max \|p\| or \|δ\| |
|---|---|---|---|---|
| ground (exact clearance 2e-7/3e-7/5e-18) F0+P | −4.5e-2 / −4.7e-2 / −5.8e-2 | 0.078 | −3e-4 | 0 |
| ground, current (slaved start) | +2e-7 / +3e-7 / −6e-17 | 0.043 | +0.13 | 0.37 |
| ground, TR | −3.9e-5 / −2.0e-5 / −4.7e-5 | 0.102 | **+0.94** | 0.13 |
| Gibbs (exact clearance 1.0e-2/1.8e-2/3.5e-2) F0+P | +2.1e-3 / +9.9e-3 / +2.7e-2 | 0.200 | +6e-5 | 0 |
| Gibbs, current | +3.9e-3 / +1.0e-2 / +2.9e-2 | 0.190 | +1.3e-3 | 1.5e-2 |
| Gibbs, TR | identical to F0+P (barrier never active) | 0.200 | +6e-5 | 0 |

**Energy drift diagnosed** (`tools/tr_multiplier_energy.py`, `results/tr_multiplier_energy_H4.log`): the barrier
acts only for t < 7 a.u.; afterwards force = 0, `|p|` stays at 0.136, every eigenvalue moves into the interior
(1e-2 by t = 50), and E rises linearly at 0.020 Ha/a.u. A frictionless momentum added to a first-order flow has no
restoring force in the cone interior, so the impulse persists as a constant drift. Reversible but not conservative.

**Reversibility** (10 a.u. forward, Θ, 10 a.u., Θ; ground; `|X_back − X_0|/|X_0|`): F0+P 7e-15, current 7.6e-2,
TR 5.8e-3 at dt = 0.002. Repeat (`results/tr_multiplier_revdt_H4.log`): 8.0e-3 at dt = 0.004, 6.8e-3 at dt = 0.002.
Not RK4 truncation (that would fall 16× per halving); dt-independent and not reproducible run to run, so consistent
with round-off amplified by the stiff barrier bounces (ω = sqrt(κ/m) = 141) — a sensitivity, not a parity defect. Not
proven.

**Readings.** (i) Restoring time-reversal parity removes the multiplier's damage to the sum rules exactly.
(ii) At the mixed state no multiplier variant matters: the cone is never reached and the dipole error (0.19–0.20)
exceeds the exact signal (0.16). The spectral error there is the λ_3 = 0 closure itself. (iii) A momentum-type
positivity variable is the wrong reversible construction: it trades positivity for unbounded energy drift. A
reversible positivity term must be first order, odd, and make the field tangent to the cone boundary.
