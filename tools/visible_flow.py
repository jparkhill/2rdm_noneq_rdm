#!/usr/bin/env python3
r"""Rank-2 EOM carrying the VISIBLE part of the 3-cumulant as a second pair-matrix variable, with a first-order,
time-reversal-odd tangent-flow positivity term.  Library (exec-split like tools/sumrules.py); the drivers are
tools/visible_checks.py, tools/visible_sumrules.py, tools/visible_propagate.py, tools/visible_bench.py.

SYMBOLS (H4 trapezoid, STO-3G, M = 8 spin orbitals, N = 4; no bath anywhere)
  gamma_k[p1..pk;q1..qk] = <a+_p1..a+_pk a_qk..a_q1>;  X[(pv),(qw)] = 2 gamma_2[p,v,q,w] on sorted pairs p<v, q<w
  (28 x 28 Hermitian);  gamma_1 = Tr_2 gamma_2/(N-1), (Tr_2 g)[p,q] = sum_s g[p,s,q,s];
  lambda_2 = gamma_2 - (gamma_1 gamma_1 - exchange);  sep_3(gamma_1, lambda_2) = MKNO expansion of gamma_3 without its
  lambda_3 term;  sep_4(gamma_1, lambda_2, lambda_3) likewise without lambda_4.
  Exact rank-2 EOM:  d gamma_2/dt = Drift_2[gamma_2] + C_3[gamma_3],  C_3 = the 8 gamma_3 terms of wick.terms(2)
  (1/4 V contracted with gamma_3 over three indices).  F0(X) = Drift_2 + C_3[sep_3] (pair-matrix form).
  Phi = C_3[lambda_3] (pair matrix): the ONLY way lambda_3 enters the rank-2 equation.  Exactly, dX/dt = F0(X) + Phi.
  Constraint functional C (fixed, M^2 + 1 real rows) on a pair-matrix rate F:  C(F) = ( Tr_2 F / (2(N-1)) as a real
  M^2-vector ,  Re<gradE, F> ),  E = <gradE, X> the energy.  C^+ = min-norm right inverse, P_perp = 1 - C^+ C.

EQUATIONS PROPAGATED.  State (X, Phi_perp), both 28 x 28 Hermitian, Phi_perp in ker C.
  dX/dt        = F0(X) + delta_H(X) + Phi_perp + T(X; F0 + delta_H + Phi_perp)
  delta_H(X)   = C^+ ( exact gamma_1 rate - Tr_2-part of F0 ,  -Re<gradE, F0> )         [algebraic; = C^+ C Phi exactly]
  Phi_tot      = delta_H + Phi_perp
  lambda_3^vis = C_3^+ Phi_tot = C_3^T (C_3 C_3^T)^+ Phi_tot       (min-norm lift; fixed V-only operator, rcond 1e-8)
  dPhi_perp/dt = P_perp C_3[ Drift_3[sep_3 + lambda_3^vis] + C_4[ sep_4(gamma_1, lambda_2, lambda_3^vis) ]
                             - (d sep_3/dt along the actual dX/dt) ]
  i.e. C_3 applied to the rank-3 EOM of lambda_3 with lambda_4 = 0 (MKNO route) and lambda_3 replaced by its visible
  part.  APPROXIMATIONS: (1) lambda_4 = 0 in gamma_4; (2) lambda_3 -> C_3^+ C_3 lambda_3 inside the Phi equation
  (the hidden part Q lambda_3 and its memory are dropped: one-level Mori-Zwanzig); nothing else.
  Tangent-flow term T (first order, no extra variable): Gauss-Seidel sweeps over the cones P in (D, Q, G),
      F <- F - P_perp adj_P( g(P)^{1/2} Pdot(F) g(P)^{1/2} ) / s_P ,    g(x) = exp(-(x/eps)^2), eps = 1e-3,
  Pdot(F) = rate of the cone matrix induced by the pair rate F (linear), adj_P its adjoint, s_P = 1/4, 1/4, 1
  (adj_P Pdot = s_P on contraction-free F), NSWEEP sweeps; T = F_final - F_initial.  Pdot is evaluated from the
  CURRENT corrected rate inside each sweep (a truncated Gauss-Seidel iteration toward the implicit solution), not
  solved exactly.
  Theta (time reversal):  (X, Phi_perp, t) -> (X*, -Phi_perp*, -t).
  LEVELS (env VIS_LEVELS, default 1).  Level L carries Phi_j = C_3 D_3^j lambda_3, j = 0..L-1 (D_3 = the exact,
  state-independent rank-3 drift; Phi_0 = Phi): the first L members of the Mori/Krylov chain of Stage 1.  The lift is
  then the min-norm lambda_3 reproducing all L of them, lambda_3^vis = B^+ (Phi_tot, Phi_1, ..), B = [C_3; C_3 D_3; ..],
  and dPhi_j/dt = C_3 D_3^j [d lambda_3/dt] with the same right-hand side.  Theta: Phi_j -> (-1)^(j+1) Phi_j*.
"""
import sys, os
SYSTEM = os.environ.get("VIS_SYSTEM", "H4")
src = open("tools/sumrules.py").read().split("\nw = np.exp(")[0]
if SYSTEM != "H4":          # extensivity screen only: tools/visible_systems.py
    assert 'S = r3.system("H4")' in src; src = src.replace('S = r3.system("H4")', 'import visible_systems; S = visible_systems.get(%r)' % SYSTEM)
exec(src)
from rank3_flow import wick_compiled, Path, sym_project

EPS_T = float(os.environ.get("VIS_EPS", "1e-3")); NSWEEP = int(os.environ.get("VIS_NSWEEP", "3"))
LEVELS = int(os.environ.get("VIS_LEVELS", "1"))
# ---------------------------------------------------------------- C_3, D_3 as dense matrices on packed real coordinates
_sh = {"V": (M,) * 4, ("G", 3): (M,) * 6}
_c3_terms = [(c, Path(e, [_sh[k] for k in ks])) for c, e, ks in wick_compiled(2) if ("G", 3) in ks]
def C3(g3):
    """gamma_3-part of the exact rank-2 rate, as a 4-index tensor."""
    tot = 0
    for c, P in _c3_terms: tot = tot + c * P(F3.V, g3)
    return tot
def _matrix_of(f, Pin, Pout):
    A = np.zeros((Pout.nv, Pin.nv))
    for i in range(Pin.nv):
        e = np.zeros(Pin.nv); e[i] = 1.0; A[:, i] = Pout.hv(Pout.pack(f(Pin.unpack(T(Pin.hm(e))))).cpu().numpy())
    return A
_cache = "results/visible_ops_%s.npz" % SYSTEM; _t0 = time.time()
if os.path.exists(_cache): _z = np.load(_cache); C3m, D3m = _z["C3m"], _z["D3m"]
else:
    C3m = _matrix_of(C3, P3, P2); D3m = _matrix_of(lambda g: F3.drift_core(g, hermitian=True), P3, P3); np.savez(_cache, C3m=C3m, D3m=D3m)
n2v, n3v = P2.nv, P3.nv
# visible map B = [C_3; s_1 C_3 D_3; ...; s_{L-1} C_3 D_3^{L-1}]  (s_j: block rescaled to the spectral norm of C_3)
_blocks = [C3m]; BSCALE = [1.0]; _n0 = np.linalg.norm(C3m, 2)
for _j in range(1, LEVELS):
    _b = _blocks[-1] / BSCALE[-1] @ D3m; BSCALE.append(_n0 / np.linalg.norm(_b, 2)); _blocks.append(_b * BSCALE[-1])
RCOND = float(os.environ.get("VIS_RCOND", "1e-8"))      # singular values of B below RCOND x largest are dropped in the lift (fixed)
Bm = np.vstack(_blocks); _s = np.linalg.svd(Bm, compute_uv=False); RANK_B = int((_s > RCOND * _s[0]).sum())
RANK_C3 = int(np.linalg.matrix_rank(C3m, 1e-8))
LIFT = torch.as_tensor(np.linalg.pinv(Bm, rcond=RCOND), dtype=torch.float64, device=dev)      # (3136, 784 L): B^+
Bt = torch.as_tensor(Bm, dtype=torch.float64, device=dev)
print("visible map: %d level(s), B %s, rank %d (rank C_3 = %d, dim gamma_3 = %d), smallest kept singular value %.2e / largest %.2e; built in %.0fs"
      % (LEVELS, Bm.shape, RANK_B, RANK_C3, n3v, _s[RANK_B - 1], _s[0], time.time() - _t0), flush=True)
_iu2 = torch.as_tensor(np.array(P2.iu), device=dev); _iu3 = torch.as_tensor(np.array(P3.iu), device=dev)
def _hv(Y, iu):
    Y = 0.5 * (Y + Y.conj().T); o = Y[iu[0], iu[1]]
    return torch.cat([torch.real(torch.diagonal(Y)), np.sqrt(2) * o.real, np.sqrt(2) * o.imag])
def _hm(v, n, iu):
    Y = torch.zeros((n, n), dtype=C, device=dev); k = iu.shape[1]
    z = torch.complex(v[n:n + k], v[n + k:]) / np.sqrt(2)
    d = _ar.setdefault(n, torch.arange(n, device=dev))        # device-side indices (CUDA-graph capturable)
    Y[iu[0], iu[1]] = z; Y[iu[1], iu[0]] = z.conj(); Y[d, d] = v[:n].to(C); return Y
_ar = {}
assert nrm(th.to_mat2(P2.unpack(T(P2.hm(np.arange(P2.nv) * 1.0)))) / 2 - T(P2.hm(np.arange(P2.nv) * 1.0))) < 1e-12   # pair orderings agree
vec2 = lambda Phi: _hv(Phi / 2, _iu2)                    # pair matrix (X-normalisation) -> packed real coordinates
mat2 = lambda v: 2 * _hm(v, P2.nT, _iu2)
vec3 = lambda l3: _hv(P3.pack(l3), _iu3)                 # 6-index Hermitian antisymmetric tensor -> packed real coordinates
ten3 = lambda v: P3.unpack(_hm(v, P3.nT, _iu3))
def C3mat(l3):
    """Phi = pair matrix of C_3[l3]."""
    return th.to_mat2(C3(l3))
def vis_project(l3):
    """B^+ B l3: the visible part of a 6-index Hermitian antisymmetric tensor."""
    return ten3(LIFT @ (Bt @ vec3(l3)))
# Theta on the visible vector: block j holds C_3 D_3^j lambda_3 -> (-1)^(j+1) conj
_n = P2.nT; _k = _iu2.shape[1]
_conj = torch.cat([torch.ones(_n + _k, dtype=torch.float64, device=dev), -torch.ones(_k, dtype=torch.float64, device=dev)])
TH_SIGN = torch.cat([(-1.0) ** (j + 1) * _conj for j in range(LEVELS)])

# ---------------------------------------------------------------- product rule on MKNO term lists
def dsum(terms, tab, dtab):
    tot = 0
    for sg, P, keys in terms:
        for i, k in enumerate(keys):
            if k in dtab:
                ops = [tab[kk] for kk in keys]; ops[i] = dtab[k]; tot = tot + sg * P(*ops)
    return tot
def cum2(g2):
    g1 = th.g1_of(g2); tab = {("G", 1): g1}; tab[("L", 2)] = g2 - F3._sum(F3.sep[2], tab); return g1, tab
def lambda3_rate(tab, g1d, g2d, exact_g4=None):
    """d lambda_3/dt from the rank-3 EOM with gamma_4 = sep_4(tab) (lambda_4 = 0) [or exact_g4 if given], for
    gamma_3 = sep_3(tab) + tab[L3], along the lower-rank rates (g1d, g2d)."""
    g3 = F3._sum(F3.sep[3], tab) + tab[("L", 3)]
    if exact_g4 is None: r3_ = F3.drift_core(g3, hermitian=True) + F3.collision_fact(tab, hermitian=True)
    else: r3_ = F3.rate_wick({("G", 3): g3, ("G", 4): exact_g4})
    l2d = g2d - dsum(F3.sep[2], tab, {("G", 1): g1d})
    return r3_ - dsum(F3.sep[3], tab, {("G", 1): g1d, ("L", 2): l2d})

# ---------------------------------------------------------------- constraints (contraction + energy), from FastFlow
def delta_H(g1, g2, F0m):
    r = torch.cat([th.hvec(th.exact_g1dot(g1, g2) - th.g1_of(th.from_mat2(F0m))), (-torch.real(torch.trace(th.gradE.conj().T @ F0m)))[None]])
    return th.C_particular(r)
P_perp = th.P_perp

# ---------------------------------------------------------------- tangent-flow term
# Evaluated on the CPU with the fixed linear maps as dense matrices on packed real coordinates (the matrices are
# 28 x 28 and 64 x 64; GPU eigh is slower than numpy at this size).  A_P: vec2(F) -> coordinates of Pdot(F).
_S = (0.25, 0.25, 1.0)
def _np_hv(Y):
    n = Y.shape[0]; iu = np.triu_indices(n, 1); Y = 0.5 * (Y + Y.conj().T)
    return np.concatenate([np.real(np.diag(Y)), np.sqrt(2) * Y[iu].real, np.sqrt(2) * Y[iu].imag])
def _np_hm(v, n):
    iu = np.triu_indices(n, 1); k = len(iu[0]); Y = np.zeros((n, n), dtype=complex); Y[np.diag_indices(n)] = v[:n]
    z = (v[n:n + k] + 1j * v[n + k:]) / np.sqrt(2); Y[iu] = z; Y.T[iu] = z.conj(); return Y
_cdim = (P2.nT, P2.nT, M * M)
_AP = [np.zeros((n * n, n2v)) for n in _cdim]; _PP = np.zeros((n2v, n2v))
for _i in range(n2v):
    _e = torch.zeros(n2v, dtype=torch.float64, device=dev); _e[_i] = 1.0; _F = mat2(_e); _r = th.cone_rates(_F)
    for _c in range(3): _AP[_c][:, _i] = _np_hv(_r[_c].cpu().numpy())
    _PP[:, _i] = vec2(P_perp(_F)).cpu().numpy()
# vec2 coordinates are hv(F/2): |vec2(F)| = |F|/2, so the Frobenius adjoint is A^T/4 in these coordinates.
_APt = [torch.as_tensor(a, dtype=torch.float64, device=dev) for a in _AP]
_PATt = [torch.as_tensor(_PP @ _AP[c].T / (4 * _S[c]), dtype=torch.float64, device=dev) for c in range(3)]      # P_perp adj_P / s_P
_iuc = [torch.triu_indices(n, n, 1, device=dev) for n in _cdim]
TSTAT = {"calls": 0, "active": 0, "maxT": 0.0}
def tangent(g1, g2, F, nsweep=None, eps=None, info=None):
    """T(X; F): see module docstring. Returns the correction (pair matrix in ker C).  eigh on the CPU (faster than
    the GPU at 28 x 28 / 64 x 64), sweeps with the dense fixed maps on the GPU."""
    nsweep = NSWEEP if nsweep is None else nsweep; eps = EPS_T if eps is None else eps
    Ws = []; TSTAT["calls"] += 1
    for Pm in th.cones(g1, g2):
        x, U = np.linalg.eigh(Pm.cpu().numpy()); w = np.exp(-0.5 * (x / eps) ** 2); k = w > 1e-30
        Ws.append(T((U[:, k] * w[k]) @ U[:, k].conj().T) if k.any() else None)      # g(P)^{1/2}
    if all(W is None for W in Ws): return torch.zeros_like(F)
    f0 = vec2(F); f = f0
    soft = lambda c, fv: Ws[c] @ _hm(_APt[c] @ fv, _cdim[c], _iuc[c]) @ Ws[c]
    for _ in range(nsweep):
        for c in range(3):
            if Ws[c] is not None: f = f - _PATt[c] @ _hv(soft(c, f), _iuc[c])
    if info is not None:      # soft null-block rates before / after
        info["before"] = [nrm(soft(c, f0)) if Ws[c] is not None else 0.0 for c in range(3)]
        info["after"] = [nrm(soft(c, f)) if Ws[c] is not None else 0.0 for c in range(3)]
    Tm = mat2(f - f0); TSTAT["active"] += 1; TSTAT["maxT"] = max(TSTAT["maxT"], nrm(Tm))
    return Tm
def tangent_gpu(g1, g2, F, nsweep=None, eps=None):
    """Same term through the adjoint maps of dyndelta_fast on the GPU (reference for the dense CPU version)."""
    nsweep = NSWEEP if nsweep is None else nsweep; eps = EPS_T if eps is None else eps; Ws = []
    for Pm in th.cones(g1, g2):
        x, U = torch.linalg.eigh(0.5 * (Pm + Pm.conj().T)); Ws.append((U * torch.exp(-0.5 * (x / eps) ** 2)[None, :].to(C)) @ U.conj().T)
    adjs = (th.Ddot_adj, th.Qdot_adj, th.Gdot_adj); Fc = F
    for _ in range(nsweep):
        for i in range(3):
            Pd = th.cone_rates(Fc)[i]; Fc = Fc - P_perp(adjs[i](Ws[i] @ (0.5 * (Pd + Pd.conj().T)) @ Ws[i])) / _S[i]
    return Fc - F

# Diagnostic ablation (env VIS_HIDDEN=1): keep the hidden part of the INITIAL exact cumulant, (1 - B^+ B) lambda_3(0),
# as a static tensor added to the lift (the Mori-Zwanzig "noise" term frozen at its initial value). Zero by default.
HIDDEN_ON = os.environ.get("VIS_HIDDEN", "0") == "1"
HID = torch.zeros((M,) * 6, dtype=C, device=dev)
# ---------------------------------------------------------------- the flows.  y = (gamma_2 4-index, phi real vector)
# phi = B lambda_3 in packed real coordinates (784 per level); its first block is vec2(Phi_perp).
def make_rate(tangent_on=True, phi_on=True):
    def rate(y):
        g2, phi = y; g1, tab = cum2(g2)
        F0m = th.F0(g1, g2); dH = delta_H(g1, g2, F0m)
        Php = mat2(phi[:n2v]) if phi_on else 0
        F = F0m + dH + Php
        Xd = F + (tangent(g1, g2, F) if tangent_on else 0)
        g2d = th.from_mat2(Xd)
        if not phi_on: return (g2d, torch.zeros_like(phi))
        v = phi.clone(); v[:n2v] = vec2(dH + Php)
        tab[("L", 3)] = ten3(LIFT @ v) + HID
        phid = Bt @ vec3(lambda3_rate(tab, th.g1_of(g2d), g2d))
        phid[:n2v] = vec2(P_perp(mat2(phid[:n2v])))
        return (g2d, phid)
    return rate
vis_rate = make_rate(True, True)          # (X, Phi) + tangent flow            [the new EOM]
vis_rate_noT = make_rate(False, True)     # (X, Phi), no positivity term       [ablation]
f0H_T_rate = make_rate(True, False)       # F0 + delta_H + tangent flow, no Phi [ablation]
f0H_rate = make_rate(False, False)        # F0 + delta_H (contraction + energy min-norm), no Phi, no tangent
def f0P_rate(y): return r2_F0P((y[0],)) + (torch.zeros_like(y[1]),)      # baseline F0+P of docs/SUMRULES.md (contraction only)

# ---------------------------------------------------------------- CUDA-graph versions (same equations, same code paths)
def _capture(fn, shapes):
    """CUDA graph of fn over static inputs (removes per-kernel launch overhead; all shapes static, no data-dependent
    control flow inside).  shapes: list of (shape, dtype)."""
    ins = [torch.zeros(sh, dtype=dt, device=dev) for sh, dt in shapes]
    st = torch.cuda.Stream(); st.wait_stream(torch.cuda.current_stream())
    with torch.cuda.stream(st):
        for _ in range(3): fn(*ins)
    torch.cuda.current_stream().wait_stream(st)
    g = torch.cuda.CUDAGraph()
    with torch.cuda.graph(g): outs = fn(*ins)
    def run(*args):
        for a_, b_ in zip(ins, args): a_.copy_(b_)
        g.replay(); return tuple(o.clone() for o in outs)
    return run
def make_rate_graph(tangent_on=True, phi_on=True):
    F8 = torch.float64; s4 = ((M,) * 4, C); sp = ((n2v * LEVELS,), F8); s2 = ((base.nP,) * 2, C)
    def stageA(g2, phi):                       # -> F (bare pair rate), delta_H, cones
        g1 = th.g1_of(g2); F0m = th.F0(g1, g2); dH = delta_H(g1, g2, F0m)
        F = F0m + dH + (mat2(phi[:n2v]) if phi_on else 0); D, Q, G = th.cones(g1, g2)
        return F, dH, D, Q, G
    def stageB(g2, phi, dH, Xd):               # -> gamma_2 rate, phi rate
        g1, tab = cum2(g2); g2d = th.from_mat2(Xd)
        if not phi_on: return g2d, torch.zeros_like(phi)
        v = phi.clone(); v[:n2v] = vec2(dH + mat2(phi[:n2v])); tab[("L", 3)] = ten3(LIFT @ v) + HID
        phid = Bt @ vec3(lambda3_rate(tab, th.g1_of(g2d), g2d)); phid[:n2v] = vec2(P_perp(mat2(phid[:n2v])))
        return g2d, phid
    def sweeps(F, W0, W1, W2):
        Ws = (W0, W1, W2); f0 = vec2(F); f = f0
        for _ in range(NSWEEP):
            for c in range(3): f = f - _PATt[c] @ _hv(Ws[c] @ _hm(_APt[c] @ f, _cdim[c], _iuc[c]) @ Ws[c], _iuc[c])
        return (mat2(f - f0),)
    gA = _capture(stageA, [s4, sp]); gB = _capture(stageB, [s4, sp, s2, s2])
    gS = _capture(sweeps, [s2] + [((n, n), C) for n in _cdim]) if tangent_on else None
    def rate(y):
        g2, phi = y; F, dH, D, Q, G = gA(g2, phi); Xd = F
        if tangent_on:
            TSTAT["calls"] += 1; Ws = []; act = False
            for Pm in (D, Q, G):
                x, U = np.linalg.eigh(Pm.cpu().numpy()); w = np.exp(-0.5 * (x / EPS_T) ** 2); k = w > 1e-30; act = act or bool(k.any())
                Ws.append((U[:, k] * w[k]) @ U[:, k].conj().T)
            if act:
                Tm = gS(F, *[T(W) for W in Ws])[0]; Xd = F + Tm; TSTAT["active"] += 1; TSTAT["maxT"] = max(TSTAT["maxT"], nrm(Tm))
        return gB(g2, phi, dH, Xd)
    return rate

def exact_phi(G):
    """phi(0) = B lambda_3 (first block P_perp-projected) from exact RDMs G = {2: gamma_2, 3: gamma_3} of the FCI state.
    Returns (phi, Phi = full pair matrix C_3[lambda_3], lambda_3)."""
    g1, tab = cum2(G[2]); l3 = G[3] - F3._sum(F3.sep[3], tab)
    phi = Bt @ vec3(l3); Phi = mat2(phi[:n2v]); phi[:n2v] = vec2(P_perp(Phi))
    if HIDDEN_ON: HID.copy_(l3 - ten3(LIFT @ (Bt @ vec3(l3))))
    return phi, Phi, l3
theta = lambda y: (y[0].conj(), TH_SIGN * y[1])
E_of = lambda g2: float(np.real(np.einsum("pq,pq", h, th.g1_of(g2).cpu().numpy()) + 0.25 * np.einsum("pvqw,pvqw", V, g2.cpu().numpy())))
def cone_mins(g2):
    return [float(torch.linalg.eigvalsh(0.5 * (P + P.conj().T)).min()) for P in th.cones(th.g1_of(g2), g2)]
def state_rho(name, kT=0.5):
    if name == "ground": return np.outer(Ue[:, 0], Ue[:, 0].conj())
    w = np.exp(-(es - es[0]) / kT); w /= w.sum(); return (Ue * w) @ Ue.conj().T
# ==== END LIBRARY
