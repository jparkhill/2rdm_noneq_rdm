# Propagating the closed rank-3 equation of motion (λ₄ = 0)

Code: `tools/rank3_flow.py` (modes `validate`, `bench M…`, `prop T dt out {pure|thermal}`).
System unless stated: H4 asymmetric trapezoid (`cs.H4`), STO-3G, M = 8 spin-orbitals, N = 4, sector dim 70;
H3 bent (`cs.H3`), M = 6, N = 3 for the N = 3 question. Thermal = Gibbs at kT = 0.5 Ha of the FCI Hamiltonian.
Kick = `exp(−i·0.3·μ_x)` applied to the N-electron density operator, RDMs taken afterwards (never to an RDM).

## 1. The approximation

**Equation propagated.** The exact rank-3 Heisenberg equation

    d/dt γ₃[p,v,x,q,w,y] = i ⟨[H, a⁺_p a⁺_v a⁺_x a_y a_w a_q]⟩ = D₃[h,V; γ₃] + Φ₃[V; γ₄]

with `H = Σ h[r,s] a⁺_r a_s + ¼ Σ V[r,t,s,u] a⁺_r a⁺_t a_u a_s` (V antisymmetric in (r,t) and in (s,u)), and
`γ_k[P;Q] = ⟨a⁺_{P1}…a⁺_{Pk} a_{Qk}…a_{Q1}⟩`. The Wick term list is `qdiss.eom.wick.terms(3)`: 30 terms, of which
18 contain γ₃ (the drift D₃: 6 with h, 12 with V) and 12 contain γ₄ (the collision Φ₃).

**State variable: γ₃ only** (M⁶ complex numbers). Every evaluation derives

    γ₂[p,v,q,w] = Σ_s γ₃[p,v,s,q,w,s] / (N−2)        ("Tr₃", contraction over the last ket/bra pair)
    γ₁[p,q]     = Σ_s γ₂[p,s,q,s] / (N−1)
    λ₂ = γ₂ − sep₂(γ₁),   λ₃ = γ₃ − sep₃(γ₁, λ₂)

where `sep_k` is the MKNO cumulant expansion of γ_k (`mkno.gamma_to_cumulants`) with its own λ_k term removed.

**Reconstructed:** γ₄ → sep₄(γ₁, λ₂, λ₃). **Truncated:** λ₄ = 0. Nothing else is approximated: the drift, the
Wick list, the contractions and the cumulant definitions are exact. No bath, no positivity correction.

## 2. The exact equation in core form (derived, then checked term by term against the Wick list)

Every one of the 12 V-drift terms is ¼ V contracted with γ₃ over one pair; every one of the 12 collision terms is
¼ V contracted with γ₄ over three indices. Because V is antisymmetric in its pairs, the Wick terms come in pairs
(e.g. δ(p,s) and δ(p,u)) that are equal, giving 2 × ¼ = ½. Define

    W [p,v,x; q,w,y] = Σ_{r,t}   V[r,t,p,v] γ₃[r,t,x; q,w,y]            (ket pair (p,v) scattered)
    Wl[p,v,x; q,w,y] = Σ_{s,u}   V[q,w,s,u] γ₃[p,v,x; s,u,y]            (bra pair (q,w) scattered)
    U [p,v,x; q,w,y] = Σ_{r,t,u} V[r,t,p,u] γ₄[r,t,v,x; q,u,w,y]         (ket index p scattered with a spectator)
    L [p,v,x; q,w,y] = Σ_{t,s,u} V[q,t,s,u] γ₄[p,t,v,x; s,u,w,y]         (bra index q scattered with a spectator)

and the antisymmetrisers over the ket triple (bra indices fixed) and over the bra triple (ket indices fixed)

    (A₂W)[p,v,x]  = W[p,v,x] − W[p,x,v] + W[v,x,p]        (A₂Wl)[q,w,y] = Wl[q,w,y] − Wl[q,y,w] + Wl[w,y,q]
    (A₁U)[p,v,x]  = U[p,v,x] − U[v,p,x] + U[x,p,v]        (A₁L)[q,w,y]  = L[q,w,y] − L[w,q,y] + L[y,q,w]

Then, exactly,

    D₃ = D₃^h + (i/2)(A₂W − A₂Wl),        Φ₃[γ₄] = (i/2)(A₁U − A₁L),

with D₃^h the 6 one-body Wick terms (O(M⁷)), and for Hermitian γ₃, γ₄: **Wl = W†, L = U†** (as M³×M³ matrices),
so only W and U need be computed. Equivalently D₃ = i[K₃, Mat₃] with the explicit three-particle cluster
Hamiltonian K₃ (`tools/rank3_structure.py`, already established at 2e-15).

Checks (`validate`, exact γ₃, γ₄ from ρ, 8 states: H4 and H3 × {ground, kicked ground, Gibbs, kicked Gibbs}):

| check | worst over 8 states |
|---|---|
| compiled Wick rank-3 list with exact γ₄ vs ρ-level `−i[H,ρ]` → γ₃ (ground truth) | 3.3e-14 abs (6.5e-14 rel.) |
| collision core form vs the 12 Wick γ₄ terms | 5.5e-15 rel. |
| L = U† | 3.2e-15 |
| drift core form vs the 18 Wick γ₃ terms | 8e-14 rel. (H3 ground, tiny scale), else ≤ 1.3e-14 |
| GPU RDMs vs `bath_contract.rdm_of_rho` (fullci ladders), k = 1..3 | 4.4e-16 |

## 3. The closure: sep₄ by cumulant class, and how to contract it without forming γ₄

sep₄ has 130 terms (the 131 of `mkno.gamma_to_cumulants` at k = 4 minus λ₄). With ket indices {a,b,c,d} and bra
indices {e,f,g,h}, by class:

| class | terms in sep₄ | structure |
|---|---|---|
| γ₁⁴ | 24 | Σ_π sgn(π) Π γ₁[i, π(i)] (the determinant) |
| γ₁² λ₂ | 72 | 6 ket pairs × 6 bra pairs into λ₂, × 2 matchings of the remaining two γ₁ |
| λ₂ λ₂ | 18 | 3 ket pairings × 6 bra assignments |
| γ₁ λ₃ | 16 | 4 ket × 4 bra indices on the γ₁ |
| λ₄ | 1 | **dropped** |

Substituting into U (and L) and identifying terms related by V's antisymmetry in its summed pair (r↔t in U,
s↔u in L; done symbolically with `mkno.canon`) leaves **78 terms per core**: γ₁⁴ 12, γ₁²λ₂ 42, λ₂λ₂ 12, γ₁λ₃ 12.
Each is contracted pairwise along numpy's optimal path. Cost per term (time M^k = number of distinct indices in
the most expensive pairwise step; memory = largest intermediate), at any M:

| class | terms | time | largest intermediate | cheapest order, worst term (example) |
|---|---|---|---|---|
| γ₁⁴ | 12 | M⁶ (all 12) | M⁶ | V·γ₁ → M⁴, then successive γ₁ (outer products) |
| γ₁² λ₂ | 42 | M⁶ (33), M⁷ (9) | M⁶ | `rtpu,ry→tpuy`; `xu,tpuy→xtpy`; `tvqw,xtpy→…` (M⁷) |
| λ₂ λ₂ | 12 | M⁶ (3), M⁷ (9) | M⁶ | `rtpu,txqu→rpxq` (M⁶); `rvwy,rpxq→…` (M⁷) |
| γ₁ λ₃ | 12 | M⁷ (7), **M⁸ (5)** | M⁶ | `rtpu,xu→rtpx` (M⁵) then `rtvqwy,rtpx→…` (M⁸) |
| drift W (exact part) | 1 | **M⁸** | M⁶ | pair-space GEMM Σ_{rt} V[rt,pv] γ₃[rt,x;qwy] |
| λ₃ = γ₃ − sep₃ | 15 | M⁶ | M⁶ | |

**The overall scaling is set by the γ₁λ₃ class and by the exact drift, both O(M⁸)**: the M⁸ γ₁λ₃ terms have
exactly the drift's shape (an M⁶ object contracted over a pair against a V-like M⁴ object, `(V·γ₁)[r,t,p,x]`), so
the closure does not raise the cost above that of the exact rank-3 drift. **Time O(M⁸), memory O(M⁶)**,
N-independent. Forming γ₄ instead (the "naive" path) costs O(M⁹) time (U from an M⁸ tensor) and O(M⁸) memory.

Per-class size of the collision (norms of (i/2)(A₁U − A₁L) restricted to the class, H4):

| state | γ₁⁴ | γ₁²λ₂ | λ₂λ₂ | γ₁λ₃ | total collision (exact γ₄) |
|---|---|---|---|---|---|
| ground (pure) | 1.13 | 0.65 | 0.077 | 0.31 | 1.20 |
| Gibbs kT=0.5 | 0.78 | 0.37 | 0.017 | 0.14 | 0.41 |

(classes cancel strongly against each other; none can be dropped.)

## 4. What is exact and what the truncation does (H4, M = 8, N = 4)

Exact by construction, verified: **d/dt Tr γ₃ = 0** (≤ 1.6e-14 at every state; the trace is conserved for any
Hermitian antisymmetric input), Hermiticity of the rate (≤ 2.4e-14).

What λ₄ = 0 costs, at the rate level (closed rate vs exact rate at the same exact γ₃):

| state | ‖λ₄‖ | ‖closed − exact‖ | relative | ‖Tr₄ sep₄ − (N−3)γ₃‖/‖γ₃‖ | rate contraction defect |
|---|---|---|---|---|---|
| ground (pure, stationary) | 0.268 | 0.0194 | spurious motion; 1.6% of ‖D₃‖ | 0.88% | 3.3e-3 |
| kicked ground (pure) | 0.268 | 0.0194 | 1.15% of exact rate | 0.88% | 3.3e-3 |
| Gibbs (mixed, stationary) | 0.366 | 0.0340 | spurious motion; 8.2% of ‖D₃‖ | 4.4% | 5.5e-3 |
| kicked Gibbs (mixed) | 0.366 | 0.0341 | 3.4% of exact rate | 4.4% | 5.5e-3 |

"Rate contraction defect" = ‖Tr₃(closed rate)/(N−2) − Wick₂(γ₂, γ₃)‖. Wick₂ is the rank-2 rate, which is EXACT
given γ₃. Because Tr₄ sep₄ ≠ (N−3)γ₃, the γ₂ obtained by contracting the propagated γ₃ does not move with the
exact rank-2 law; this is also why the energy (computed from γ₁, γ₂) is not conserved (§9). It is a linear
constraint on the rate (M⁴ rows) and can be imposed exactly by the same minimum-norm projection used for the
rank-2 contraction constraint (§10); not done here.

## 5. The N = 3 question (H3, M = 6, N = 3): λ₄ = 0 is NOT exact at N = 3

At N = 3, γ₄ ≡ 0, so the exact rank-3 equation is closed (D₃ alone, validated to 2–4e-15 above). The closure
substitutes sep₄ = γ₄ − λ₄ = −λ₄, which is not zero:

| H3 state | ‖sep₄‖ (exact γ₄ = 0) | ‖Tr₄ sep₄‖/‖γ₃‖ (exact 0) | ‖closed − exact rate‖ | relative |
|---|---|---|---|---|
| ground (pure, stationary) | 0.224 | 1.4% | 0.0166 | exact rate is 0 (and ‖D₃‖ = 3e-15): closure moves a stationary state |
| kicked ground (pure) | 0.224 | 1.4% | 0.0166 | 0.82% of exact rate |
| Gibbs (mixed, stationary) | 0.467 | 15% | 0.0345 | exact rate 0; closure moves it |
| kicked Gibbs (mixed) | 0.467 | 15% | 0.0346 | 8.6% of exact rate |

So your suspicion is right: the λ₄ = 0 rank-3 closure **loses exactness at k = N**, and the error at N = 3 is
the same size as the genuine truncation error at N = 4 (compare §4: 0.0194 / 0.034 absolute, 1.1% / 3.4%).
For a mixed state it is worse than at N = 4 in relative terms. The same is true one rank down (λ₃ = 0 at N = 2,
which is why rank-2 EOMs are never tested on two-electron systems); not re-measured here. Consequences:
- N = 3 is not a free exactness test for the rank-3 closure, and **H3 must not be used to validate it** (the
  same rule as N = 2 for rank 2); validation was therefore done against the Wick list with exact γ₄ and fullci,
  where exactness holds for any N.
- The defect is not fixed by the contraction constraint alone (Tr₄ γ₄ = 0 at N = 3 does not imply the
  three-index V-contraction U = 0). An "N-aware" reconstruction would need U[sep₄] to vanish on all 3-electron
  states, an order-general condition worth stating: *the rank-k reconstruction must vanish identically when
  N = k*. MKNO separable forms with λ_{k+1} = 0 do not satisfy it.

## 6. Implementation and validation of `tools/rank3_flow.py`

Variants of the closed rate (all complex128, torch, `cuda:0` = RTX 3090):

- `rate_naive` — form sep₄ (M⁸) from the 130 MKNO terms, evaluate the 30-term compiled Wick list.
- `rate_fact` — never forms γ₄: drift by the 18-term Wick list, collision (i/2)(A₁U − A₁L) with U and L each
  from their 78 factorised terms.
- `rate_herm` — `rate_fact` with L = U†, Wl = W† and the drift in core form (valid for Hermitian γ₃; the
  propagator keeps γ₃ Hermitian, §7). Used for propagation, wrapped in a CUDA graph (`graphed`).

| comparison | H4 (4 states) | H3 (4 states) |
|---|---|---|
| naive vs numpy reference (contract + mkno sep on numpy + `wick.gamma_dot`) | ≤ 6.1e-15 | ≤ 4.5e-14 |
| fact vs numpy reference | ≤ 1.7e-14 | ≤ 2.9e-13* |
| herm vs numpy reference | ≤ 1.8e-14 | ≤ 3.6e-13* |
| fact/naive vs YOUR scratch `flow(3, ·)` (rank3_response.py) at the stored thermal fixed point ρ_fp | 2.5e-14 / 4.4e-15 | |
| same, kicked ρ_fp | 8.0e-15 / 1.6e-15 | |

All relative to max(‖exact rate‖, ‖drift‖, ‖closed rate‖). *At the H3 stationary states the scale is 0.017
(only the spurious closed rate), so 3e-13 relative is ~5e-15 absolute. Since the numpy reference is validated
against fullci at 1e-16 (and the compiled Wick list with exact γ₄ matches ρ-level d/dt γ₃ here at ≤ 3e-14),
the GPU flow is tied to ground truth on both routes.

No bug or inconsistency was found in `qdiss.eom.wick`, `qdiss.symbolic.mkno` or `qdiss.eom.evaluate`.

## 7. A numerical instability off the physical manifold (must be handled in any rank-3 propagator)

Propagating `rate_herm` with plain RK4 (dt = 0.02, kicked pure ground state) diverged at t ≈ 11 a.u. Diagnosis:
γ₃ stayed Hermitian to 4e-14, but its **non-antisymmetric part** (‖γ₃ − A γ₃‖, A the antisymmetriser over the ket
and bra triples) grew from 3e-15 at t = 0 as e^{3.3 t}: 1e-8 at t = 5, 1e-1 at t = 10, 5e2 at t = 12, dragging
the trace with it. The closed rate, extended off the antisymmetric tensors (where the EOM is not defined), has
an unstable mode there, seeded by round-off. Fix used: after every RK4 step apply the orthogonal projector onto
Hermitian, ket- and bra-antisymmetric tensors (`sym_project`). It is the identity on every N-representable γ₃,
changes no closure term, and removed ≤ 1.2e-15 per step in all projected runs. (A packed-triple representation,
C(M,3)² instead of M⁶, would remove the problem structurally and cut memory by 36×.)

## 8. Cost

Measured, seconds per closed-rate evaluation (random Hermitian antisymmetric γ₃, random h, V; complex128;
RTX 3090; best of 2–3; another of your GPU jobs was resident, so these are upper bounds):

| M | naive (forms γ₄) | fact | herm (L=U†, drift core) | herm in CUDA graph | peak extra GPU memory (herm) | naive memory |
|---|---|---|---|---|---|---|
| 8 | 0.336 | 0.040 | 0.020 | **0.018** | 0.04 GiB | 0.76 GiB |
| 10 | 2.11 | 0.119 | **0.049** | — | 0.14 GiB | 4.5 GiB |
| 12 | out of memory (≈ 20 GiB free) | 0.255 | **0.102** | — | 0.40 GiB | > 20 GiB |
| 14 | out of memory | 1.15 | **0.427** | 0.427 | 1.0 GiB | (M⁸·16 B = 23 GiB) |
| 16 | out of memory | 2.69 | **0.952** | 0.959 | 2.25 GiB | (64 GiB) |

At M = 8–12 the factorised flow is dominated by kernel launches (≈ 300 small einsums; the CUDA graph helps
only at M = 8), so the measured growth there (effective exponent ≈ 4) is far below M⁸. From M = 14 to 16 the
measured exponent is 6.0 and rising toward 8: the drift W and the five M⁸ γ₁λ₃ terms then dominate (≈ 2/3 of
the time at M = 16). Flop count for `herm`: six O(M⁸) contractions, 48 M⁸ real flops → 0.21 TFLOP at M = 16,
i.e. the measured 0.95 s runs at ~45% of the 3090's FP64 peak. Extrapolated (M⁸ from the M = 16 point, NOT
measured): M = 20 ≈ 5.7 s, M = 24 ≈ 24 s per evaluation; memory (measured 2.25 GiB at M = 16, ∝ M⁶) ≈ 8.6 GiB at
M = 20 and ≈ 26 GiB at M = 24 (exceeds this card). Easy constant-factor wins not taken: packed antisymmetric
pairs in W and in the M⁸ γ₁λ₃ terms (×2–4), packed triples for the state (×36 memory), fusing W and the
γ₁λ₃ terms into one pair-space GEMM (they have the same shape).

**2000 a.u. RK4 at dt = 0.02, M = 8:** 10⁵ steps × 4 evaluations × 0.018 s = 7.2 × 10³ s ≈ **2.0 h** (a 40 a.u.
thermal run at dt = 0.02 took 143 s including exact-reference diagnostics every a.u., i.e. 1.99 h per 2000 a.u.).

**Paper-level statement.** *The closed rank-3 flow with γ₄ reconstructed from (γ₁, λ₂, λ₃) is evaluated without
ever forming γ₄: the collision term reduces to two three-index contractions of V with γ₄, into which the 130
separable terms are substituted and contracted pairwise. The cost is O(M⁸) time and O(M⁶) memory, independent of
N, the same order as the exact rank-3 drift; the leading cost is the γ₁λ₃ class. At M = 8 one evaluation takes
18 ms on a single consumer GPU (FP64), 2 h for a 2000 a.u. trajectory.*

## 9. Short feasibility propagation (no bath, no positivity correction)

Closed rank-3 flow (`rate_herm` in a CUDA graph) + RK4 + symmetry projection (§7). Exact reference: ρ(t) =
e^{−iHt}ρ₀e^{iHt} in the 70-dim sector, RDMs by the GPU ladder routine. Columns: trace error Tr γ₃ − N(N−1)(N−2);
energy error E(γ₁,γ₂) − E_exact with E = Σ h[p,q]γ₁[p,q] + ¼ Σ V[p,v,q,w]γ₂[p,v,q,w] (exact E is conserved);
relative Frobenius errors of γ₂ (by contraction) and γ₃; λ_min of D = γ₂ on sorted pairs p<v (28×28) and of
D₃ = γ₃ on sorted triples p<v<x (56×56, = Mat₃/6), each next to the exact value ("clearance") at the same t.

Kicked FCI ground state (pure), H4. Exact E = −5.301297 Ha.

| t (a.u.) | Tr γ₃ − 24 | E − E_ex | relF γ₂ | relF γ₃ | λ_min D (exact) | λ_min D₃ (exact) |
|---|---|---|---|---|---|---|
| 1 | −7e-14 | +1.6e-7 | 7.4e-4 | 1.6e-3 | −2.2e-4 (+7e-8) | −6.6e-4 (−7e-16) |
| 5 | −4e-13 | +6.0e-5 | 3.1e-3 | 5.6e-3 | −1.3e-3 (+5e-7) | −2.5e-3 (−7e-16) |
| 10 | −9e-13 | −2.9e-4 | 6.6e-3 | 1.15e-2 | −3.2e-3 (+2e-6) | −3.9e-3 (−1e-15) |
| 20 | −1.8e-12 | +9.0e-4 | 1.6e-2 | 2.5e-2 | −5.5e-3 (+4e-7) | −9.8e-3 (−8e-16) |
| 30 | −2.7e-12 | +2.4e-4 | 2.3e-2 | 3.6e-2 | −1.4e-2 (+4e-7) | −1.3e-2 (−7e-16) |
| 40 | −3.6e-12 | −1.3e-3 | 3.3e-2 | 5.2e-2 | −2.1e-2 (+4e-7) | −2.4e-2 (−5e-16) |
| 50 | −4.5e-12 | +3.9e-4 | 4.9e-2 | 7.7e-2 | −2.9e-2 (+1e-7) | −3.3e-2 (−7e-16) |

Kicked Gibbs state kT = 0.5 (mixed), H4. Exact E = −4.613938 Ha.

| t (a.u.) | Tr γ₃ − 24 | E − E_ex | relF γ₂ | relF γ₃ | λ_min D (exact) | λ_min D₃ (exact) |
|---|---|---|---|---|---|---|
| 1 | −9e-14 | −2.8e-5 | 2.2e-3 | 6.8e-3 | +1.09e-2 (+1.06e-2) | +1.86e-3 (+1.78e-3) |
| 5 | −5e-13 | +5.5e-4 | 8.0e-3 | 2.0e-2 | +1.35e-2 (+1.25e-2) | +2.33e-3 (+1.96e-3) |
| 10 | −1.1e-12 | +4.3e-4 | 2.1e-2 | 4.4e-2 | +1.39e-2 (+1.40e-2) | +2.41e-3 (+2.13e-3) |
| 20 | −2.1e-12 | +7.1e-4 | 3.8e-2 | 8.2e-2 | +1.51e-2 (+1.52e-2) | +1.82e-3 (+2.08e-3) |
| 30 | −3.2e-12 | +3.4e-4 | 8.6e-2 | 0.141 | +1.10e-2 (+1.39e-2) | +5.1e-4 (+2.10e-3) |
| 35 | −3.7e-12 | +5.3e-4 | 8.4e-2 | 0.147 | +1.26e-2 (+1.49e-2) | **−7.5e-5** (+2.15e-3) |
| 40 | −4.3e-12 | +2.2e-4 | 9.2e-2 | 0.161 | +1.21e-2 (+1.54e-2) | +5.7e-4 (+2.17e-3) |
| 45 | −4.8e-12 | −3.1e-4 | 0.123 | 0.193 | +8.9e-3 (+1.49e-2) | **−4.1e-4** (+2.14e-3) |
| 50 | −5.3e-12 | +2.3e-4 | 0.119 | 0.191 | +1.40e-2 (+1.45e-2) | +1.24e-3 (+2.01e-3) |

**Stability.** Both states are stable at **dt = 0.02 and at dt = 0.01** for 50 a.u. (with the symmetry
projection of §7), and the two step sizes agree to every printed digit (relF γ₂ at t = 50: 4.926e-2 / 1.188e-1
both): the errors above are closure error, not integration error. Without the projection the same runs diverge
(pure: t ≈ 11; thermal: by t = 10, ‖γ₃‖ 4.9 → 50) through the non-antisymmetric mode of §7.

Reading:
- **Trace** conserved to round-off (≤ 1e-11 after 5000 steps). **Energy** is not conserved: |E − E_ex| ≤ 2e-3
  (pure) and ≤ 9e-4 Ha (thermal), bounded and oscillating, from the rate contraction defect of §4.
- **Pure ground state:** the exact D₃ has 48 zero eigenvalues (rank C(8,1) = 8 for N = 4) and D sits at
  2e-7, so the closure exits both cones immediately and the violation grows ~linearly to −3e-2 by 50 a.u. —
  the expected hardest case, needs a barrier.
- **Thermal (mixed) state:** D stays inside and tracks the exact clearance (1.1–1.5e-2) throughout; D₃ stays
  inside until t ≈ 30, then touches its boundary (−7.5e-5 at t = 35, −4e-4 at t = 45) against an exact clearance
  of 2.1e-3: the violation is 20% of the clearance. Positivity is therefore loose but not free at rank 3.
- **Accuracy:** relF γ₂ grows roughly linearly, ≈ 2e-3/a.u. (thermal) and ≈ 7e-4/a.u. (pure) early on; at
  50 a.u. it is 5% (pure) and 12% (thermal). (No rank-2 run was made under identical conditions here, so no
  rank-2 vs rank-3 trajectory comparison is claimed.)
- Wall time: 0.016–0.020 s per evaluation including symmetry projection and all diagnostics; 50 a.u. at
  dt = 0.02 in 174–199 s.

## 10. Costed, not built

**Rank-3 one-body Davies dissipator, γ₄ separable.** `qdiss.eom.dissipator.terms(3)`: 27 γ₃ terms (two
deltas) and 12 γ₄ terms (one delta), γ₅ moments cancel (verified earlier at 1e-16). Each γ₄ term is
Σ_{a,b,d} R[a,b,c=out,d] γ₄[…] — the same three-index shape as U, with R[a,b,c,d] = Σ_j conj(l^j_ab) l^j_cd in
place of V. Differences: R has no pair antisymmetry, so the r↔t reduction is lost (≈130 instead of 78 terms per
core), and the 12 terms form two Hermitian-conjugate cores as for H. Estimate: **O(M⁸) time, O(M⁶) memory,
≈ 1.5–2× the Hamiltonian collision** (≈ +0.015 s at M = 8). The γ₃ terms are pair contractions of R with γ₃
(O(M⁸), like W). R itself per step: eig of the M×M f, J ≈ 4 M² jumps, R in O(J M⁴) = O(M⁶) — negligible. The
factorised machinery (`core_terms`, `Path`) carries over unchanged with V → R.

**Barrier on the rank-3 cones via adjoint maps.** Cones D₃, Q₃ (C(M,3) square: 56/120/220 at M = 8/10/12), T₁,
T₂ (M·C(M,2): 224/450/792). Per evaluation: build each cone from its affine form (1, 34, 10, 27 terms; each an
index permutation of γ₁..γ₃ times deltas, O(M⁶)), eigendecompose (O(n³) with n ≤ M³/2: 5e8 flops at M = 12),
softplus barrier in the eigenbasis, pull back by the adjoint of the cone-rate map (the same term lists
transposed, O(M⁶)). **O(M⁶) + O(M⁹/8) with tiny constants: < 10% of the rate at M ≤ 12.** The dynamical-δ
variable becomes an M⁶ tensor (doubles the RK4 state). The rank-3 contraction constraint (§4) has M⁴ rows; its
Gram matrix C C† (M⁴ × M⁴ = 4096² at M = 8) is built once (M⁴ adjoint applications × O(M⁶)) and pseudo-inverted
once (7e10 flops) — affordable at M = 8; at M = 12 it is 20736² (6.9 GB complex, 9e12 flops once): still
feasible on this GPU but the dominant one-time cost. Restricting to the independent (Hermitian, antisymmetric)
rows, C(M,2)² real-ish entries, cuts this ×4–8.

## 11. What blocks a long rank-3 run

Nothing blocks a long Hamiltonian-only run: it is stable, time-step-converged at dt = 0.02, and costs ≈ 2 h for
2000 a.u. at M = 8. What a USEFUL long run still needs:
1. **The symmetry projection (§7) is mandatory** — or a packed-triple representation. Without it every run
   diverges within ~10 a.u.
2. **A positivity mechanism for D₃** (and D at pure states): the thermal trajectory touches the D₃ boundary at
   ~30 a.u.; over 2000 a.u. it will cross repeatedly. The barrier machinery is costed in §10 (cheap).
3. **The rate contraction defect** (Tr₃ of the rank-3 rate ≠ exact rank-2 rate given γ₃; ~5e-3) — the cause of
   the energy error; removable by an exact linear projection (M⁴ constraints, §10).
4. **The bath** for any thermal steady-state / spectra run (costed: ≈ 1.5–2× the collision, §10).
5. The spurious motion of stationary states (Gibbs: 8% of the drift; §4) means the closure's own fixed point
   differs from the exact Gibbs state; for kicked-thermal spectra one must start from the closure's (bath-driven)
   fixed point, as was done at rank 2.

## Not verified
- M = 10/12 timings use random tensors, not molecules (cost does not depend on values).
- M = 20, 24 costs/memory are M⁸ / M⁶ extrapolations from the measured M = 16 point.
- Timings were taken while another GPU job of yours was resident; they are upper bounds.
- Dissipator and barrier costs (§10) are estimates; neither was built.
- The rank-2 analogue of the N = 3 defect (λ₃ = 0 at N = 2) was not re-measured.

---

## 12. Rank-3 bath, the rank-3 weak-bath fixed point, and the overnight kicked run (2026-11-27)

Code: `tools/rank3_bath.py` (modes `validate`, `fixedpoint`, `run T dt`). Outputs in `results/`.

**Equation propagated.** d/dt γ₃ = (closed rank-3 Hamiltonian rate of §1–6) + Diss₃, with Diss₃ the rank-3
Wick contraction (`qdiss.eom.dissipator.terms(3)`: 27 γ₃ terms, 12 γ₄ terms) of the one-body Davies generator
D[ρ] = Σ_j (L_j ρ L_j† − ½{L_j†L_j, ρ}), secular in the eigenbasis of the instantaneous f = h + W[γ₁],
f[p,q] = h[p,q] + Σ_rs V[p,r,q,s] γ₁[r,s]; Ohmic J(ω) = η ω e^{−ω}, η = 5e-4, kT = 0.5, couplings A1 = x-dipole
+ 3 random symmetric (seed 3). All jumps enter through R[a,b,c,d] = Σ_j g_j conj(l^j[a,b]) l^j[c,d]. γ₄ → sep₄
(λ₄ = 0) in BOTH the Hamiltonian and the bath part. State variable: γ₃, stored packed as the Hermitian triple
matrix Y[I,J] = γ₃[p,v,x; q,w,y] over sorted triples (56×56; Tr γ₃ = 6 tr Y); antisymmetry is structural, so
the §7 instability cannot arise. No positivity correction.

**Core form of the γ₄ part.** Each γ₄ term has exactly one R index ("slot" s ∈ {a,b,c,d}) carrying an output index
and three R indices summed against γ₄; per slot one core K_s, each term an index relabelling of K_s times the sign
of the γ₄ reordering. conj R[a,b,c,d] = R[c,d,a,b] and Hermitian γ₄ make slots (c,b) the Hermitian conjugates of
slots (a,d): Diss_γ₄ = Y₄ + Y₄† from two cores. With γ₄ → sep₄ each core has 130 terms; since K_s is antisymmetric
in its free ket (3) and free bra (2) letters, K_s = 𝒜(Σ_orbits c_orbit × representative) with 𝒜 the normalised
antisymmetriser over those letters (12 elements): **24 terms per core**. O(M⁸) time, O(M⁶) memory.
R is built vectorised (identical grouping to `bath_rank2.davies_onebody`).

**Validation** (exact γ₄ from ρ; Fock-space D[ρ] contracted to γ₃ is the ground truth):

| state | vectorised R vs davies_onebody | numpy Wick vs Fock | GPU core form, 4 slots / Y₄+Y₄† vs Fock | reduced cores vs explicit core of formed sep₄ | closure error ‖Diss₃[sep₄] − exact‖/‖exact‖ |
|---|---|---|---|---|---|
| annealed exact fixed point ρ_0.0005 (mixed) | 2e-18 | 2e-16 | 2e-16 / 2e-16 | 5e-15 | **4.1%** |
| kicked ρ_0.0005 (mixed) | 3e-18 | 4e-18 | 4e-18 / 4e-18 | 3e-15 | **2.8%** |
| kicked FCI ground state (pure) | 1e-18 | 3e-17 | 2e-17 / 2e-17 | 2e-15 | 0.46% |

(max-abs errors except the last two columns.) The bath part's trace is ≤ 8e-17 and it is Hermitian to 3e-17. At
η = 5e-4 the bath is small: ‖Diss₃‖ = 4e-3 against the Hamiltonian-closure error 2.2e-2 at the same state.

**Timing (M = 8, RTX 3090 shared with the rank-2 run):** R on CPU 0.7 ms; total closed rate (H + bath) 0.050 s
ungraphed, **0.0435 s** in a CUDA graph (packed in/out). Before the orbit reduction the bath alone was 0.080 s.

**Fixed point.** Newton in the packed Hermitian coordinates (3136 real), trace row appended, pseudo-inverse
(rcond 1e-11), finite-difference Jacobian (central, e = 1e-5, 276 s), started from γ₃ of the annealed exact
fixed point ρ_0.0005 — no continuation needed:

| Newton step | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| ‖F‖ (packed coordinates) | 3.6e-3 | 2.6e-5 | 1.1e-6 | **7.8e-11** |

| quantity at the rank-3 fixed point | closure | exact-within-A3 (ρ_0.0005) |
|---|---|---|
| Tr γ₃ − 24 | 0 | 0 |
| ‖γ₁ − exact‖/‖exact‖ | 0.0060 | — |
| ‖γ₂ − exact‖/‖exact‖ (γ₂ by contraction) | **0.0101** | — |
| ‖γ₃ − exact‖/‖exact‖ | **0.0185** | — |
| energy E(γ₁,γ₂) | −4.541942 | −4.546321 |
| λ_min D (γ₂ on pairs) | +2.75e-2 | +2.60e-2 |
| λ_min Q | +3.24e-2 | +3.37e-2 |
| λ_min G | +5.40e-2 | +5.33e-2 |
| λ_min D₃ (triple matrix Y) | +6.12e-3 | +5.56e-3 |

The fixed point is strictly inside all four cones, with clearances within 6–10% of the exact ones.

**Jacobian at the fixed point** (3136×3136, cond(eigenvectors) 1.1e2): **max Re λ = 2.8e-13** (the trace null
mode), **no growing modes** (none with Re > 1e-9 besides it). The Hamiltonian-only Jacobian's +4.5e-3 modes are
removed by the bath AND by sitting at the closure's own fixed point. All strong lines are damped at
5–8e-3 a.u.⁻¹ (lifetimes 120–200 a.u.).

Linear-response dipole lines (amplitude for the kick exp(−i·0.3 μ_x), = 0.6 |strength|), next to the exact sticks
of the kicked ρ_0.0005:

| closure line ω (amp; damping) | | exact stick ω (amp) |
|---|---|---|
| **0.7897 (0.064; 5.2e-3)**, **0.8103 (0.057; 5.8e-3)** | | **0.8202 (0.137)** |
| 0.9361 (0.045; 5.0e-3), 0.9210 (0.036; 6.0e-3) | | 0.9539 (0.031), 0.9006 (0.022) |
| 0.6060 (0.036; 5.7e-3) | | 0.6250 (0.025), 0.6232 (0.014) |
| 0.3620 (0.033; 7.3e-3) | | 0.4001 (0.015) |
| 0.4704 (0.024), 0.4342 (0.024), 0.4652 (0.013) | | 0.4461 (0.066), 0.4393 (0.021) |
| 0.5419 (0.021; 7.1e-3), 0.5519 (0.014) | | 0.5435 (0.052), 0.5594 (0.007) |
| 0.8403 (0.023), 0.7966 (0.015), 0.8074 (0.012) | | 0.8477 (0.011), 0.8033 (0.013), 0.8270 (0.007) |
| 0.8968 (0.013), 0.6815 (0.013) | | 0.9006 (0.022), 0.6869 (0.021) |

The strongest exact line 0.820 appears as a 0.790/0.810 doublet (−0.030/−0.010), as in the Hamiltonian-only
linearisation at ρ_0.0005 (rank 2 there: 0.920/0.711). Integrated strengths of the strongest groups are roughly
half the exact ones (amplitude spread over many closure modes). Not yet compared: the exact damping of each stick
under the same bath.

**Overnight run (launched 2026-11-27 23:30 CST).** Kick: exact one-body rotation γ₃ → (u*)⊗³ γ₃ u⊗³,
u = exp(−i·0.3 μ₁); on the exact state it agrees with γ₃ of U ρ U† to 1.6e-14. RK4, dt = 0.02, T = 2000 a.u., bath
on (η = 5e-4), packed Hermitian representation, no barrier; recorded every 0.5 a.u.: ⟨μ_x⟩, trace error, λ_min of
D/Q/G (from contracted γ₁, γ₂) and of Y. First negative time of each cone is printed. Exact reference ⟨μ_x⟩(t)
for the same kick/bath/state is `mu_exact` in `results/thermal_annealed_rank2_kT0.50_eta0.0005.npz` (rank-2 run).

    nohup .venv/bin/python tools/rank3_bath.py run 2000 0.02 > results/rank3_kicked_kT0.50_eta5e-4.log 2>&1 &

Log `results/rank3_kicked_kT0.50_eta5e-4.log`; checkpoints every 50 a.u. (and at the end, `done=True`) in
`results/rank3_kicked_kT0.50_eta5e-4.npz` (keys t, mu, trace, minD, minQ, minG, minD3, Y_last).
Fixed point + Jacobian + eigenvalues + strengths: `results/rank3_bath_fixedpoint_kT0.50_eta5e-4.npz`
(x = packed coordinates, J, lam, stren, ex_om, ex_amp); log `results/rank3_bath_fixedpoint_kT0.50_eta5e-4.log`.
Measured 0.171 s per RK4 step (4 rate evaluations + records; GPU shared with the rank-2 run): 1e5 steps ≈ 4.75 h,
expected finish ≈ 04:15 CST 2026-11-28. At t = 50 a.u.: trace error −1.8e-14, all cones inside (D +3.2e-2, Q +3.8e-2,
G +6.1e-2, D₃ +6.5e-3). Results of the run: NOT yet in this document.
