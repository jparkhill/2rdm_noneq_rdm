#!/usr/bin/env python3
r"""Closed RANK-3 Hamiltonian equation of motion on the GPU  (lambda_4 = 0 closure).  Run from the repo root.

EQUATION PROPAGATED
    d/dt gamma_3 = i < [H, a+_p a+_v a+_x a_y a_w a_q] >          (exact; Wick, qdiss.eom.wick.terms(3))
                 = Drift_3[h, V; gamma_3]  +  Phi_3[V; gamma_4]
with the ONE approximation  gamma_4 -> sep_4(gamma_1, lambda_2, lambda_3)  (= gamma_4 with lambda_4 set to 0).

STATE VARIABLE: gamma_3 only.  Everything else is derived from it at every rate evaluation:
    gamma_2[p,v,q,w] = sum_s gamma_3[p,v,s,q,w,s] / (N-2)           (contraction, "Tr_3")
    gamma_1[p,q]     = sum_s gamma_2[p,s,q,s] / (N-1)
    lambda_2 = gamma_2 - sep_2(gamma_1),  lambda_3 = gamma_3 - sep_3(gamma_1, lambda_2)
    sep_k = the MKNO cumulant expansion of gamma_k (qdiss.symbolic.mkno.gamma_to_cumulants) with its lambda_k
            term dropped.
Conventions: gamma_k[P;Q] = <a+_{P1}..a+_{Pk} a_{Qk}..a_{Q1}>; H = sum h[r,s] a+_r a_s + 1/4 sum V[r,t,s,u] a+_r a+_t a_u a_s.

TWO IMPLEMENTATIONS (must agree to round-off; both are checked against the numpy reference and fullci):
  naive : form sep_4 as an M^8 tensor (130 MKNO terms), then evaluate the compiled Wick rank-3 term list.
          time O(M^9), memory O(M^8).
  fact  : never form gamma_4.  Collision written in the core form (derived in docs/RANK3-PROPAGATION.md)
              Phi_3 = (i/2) ( A_up U  -  A_lo L ),
              U[p,v,x,q,w,y] = sum_{r,t,u} V[r,t,p,u] gamma_4[r,t,v,x,q,u,w,y]
              L[p,v,x,q,w,y] = sum_{t,s,u} V[q,t,s,u] gamma_4[p,t,v,x,s,u,w,y]
              (A_up U)[pvx;qwy] = U[p,v,x;..] - U[v,p,x;..] + U[x,p,v;..]   (lower indices fixed)
              (A_lo L)[pvx;qwy] = L[..;q,w,y] - L[..;w,q,y] + L[..;y,q,w]   (upper indices fixed)
          and gamma_4 -> sep_4 substituted term by term into U and L; each term is contracted pairwise along the
          numpy-optimal path.  time O(M^8), memory O(M^6).

MODES
  validate   H4 (M=8, N=4) and H3 (M=6, N=3): conventions, exact-moment check vs fullci, GPU vs numpy reference,
             naive vs fact, the N = 3 question.
  bench M..  timing / memory on random Hermitian antisymmetric tensors.
  prop T dt  short RK4 feasibility propagation (no bath, no positivity correction) vs exact rho propagation.
"""
import sys, os, time, itertools
import numpy as np, scipy.linalg as sla, torch
sys.path.insert(0, "."); sys.path.insert(0, "tools")
from qdiss.symbolic import mkno
from qdiss.eom import wick
from qdiss.eom.hamiltonian import TWO_BODY_PREFACTOR

dev = torch.device(os.environ.get("RANK3_DEV", "cuda:0") if torch.cuda.is_available() else "cpu")
C = torch.complex128
IDX = {2: (("p", "v"), ("q", "w")), 3: (("p", "v", "x"), ("q", "w", "y")), 4: (("p", "v", "x", "z"), ("q", "w", "y", "u"))}


# ----------------------------------------------------------------------------------------------- pairwise contraction
class Path:
    """An einsum compiled to a sequence of pairwise torch.einsum calls along numpy's optimal path."""

    def __init__(self, expr, shapes):
        ins, out = expr.split("->"); subs = ins.split(",")
        dummies = [np.broadcast_to(np.zeros((), dtype=complex), s) for s in shapes]
        path, info = np.einsum_path(expr, *dummies, optimize="optimal")
        self.info = info
        self.scaling = max(len(set(s.replace(",", "").replace("->", ""))) for s in self._steps(path, subs, out))
        self.out = out

    def _steps(self, path, subs, out):
        cur = list(subs); self.steps = []
        for pair in path[1:]:
            pair = tuple(sorted(pair))
            ops_sub = [cur[i] for i in pair]
            for i in sorted(pair, reverse=True): cur.pop(i)
            rest = "".join(cur) + out
            keep = "".join(dict.fromkeys(c for c in "".join(ops_sub) if c in rest))
            self.steps.append((pair, ",".join(ops_sub) + "->" + keep)); cur.append(keep)
        self.final = None if cur[0] == out else cur[0] + "->" + out
        return [e for _, e in self.steps]

    def __call__(self, *ops):
        cur = list(ops)
        for pair, e in self.steps:
            a = [cur[i] for i in pair]
            for i in sorted(pair, reverse=True): cur.pop(i)
            cur.append(torch.einsum(e, *a))
        return torch.einsum(self.final, cur[0]) if self.final else cur[0]


# ----------------------------------------------------------------------------------------------- symbolic pieces
def sep_terms(up, lo, drop_top=True):
    """MKNO expansion of gamma_k[up;lo] as (sign, factor-subscripts, keys); the lambda_k term dropped if drop_top."""
    k = len(up); out = []
    for sg, f in mkno.gamma_to_cumulants(up, lo):
        keys = [(n, r) for n, r, u, l in f]
        if drop_top and ("L", k) in keys: continue
        out.append((sg, ["".join(u) + "".join(l) for n, r, u, l in f], keys))
    return out


def cumulant_class(keys):
    """Name of the cumulant-content class of a sep_4 term."""
    c = sorted(keys)
    return {(("G", 1),) * 4: "g1^4", (("G", 1), ("G", 1), ("L", 2)): "g1^2 l2", (("L", 2), ("L", 2)): "l2 l2",
            (("G", 1), ("L", 3)): "g1 l3", (("L", 4),): "l4"}[tuple(c)]


def wick_compiled(rank=3):
    """Wick rank-k term list with deltas substituted: list of (coef, einsum expr, keys); keys 'h', 'V', ('G', m)."""
    one, two = wick.terms(rank)
    out_sub = "".join(IDX[rank][0]) + "".join(IDX[rank][1]); comp = []
    for terms, hk, hsub, pref in ((one, "h", "rs", 1.0), (two, "V", "rtsu", TWO_BODY_PREFACTOR)):
        for sign, facs in terms:
            rep = {}
            for n, r, (a,), (b,) in [f for f in facs if f[0] == "D"]:
                ha, hb = a in hsub, b in hsub
                assert ha != hb, ("delta must link H to O", facs)
                if ha: rep[a] = b
                else: rep[b] = a
            R = lambda s: "".join(rep.get(c, c) for c in s)
            subs, keys = [R(hsub)], [hk]
            for n, r, u, l in facs:
                if n == "D": continue
                subs.append(R("".join(u) + "".join(l))); keys.append((n, r))
            comp.append((1j * pref * sign, ",".join(subs) + "->" + out_sub, keys))
    return comp


def core_terms():
    """sep_4 substituted into the two collision cores U and L (see module docstring). Returns
    {'U': [(sign, expr, keys, class)], 'L': [...]} with keys 'V', ('G',1), ('L',2), ('L',3)."""
    out = {}
    for name, up, lo, vsub in (("U", ("r", "t", "v", "x"), ("q", "u", "w", "y"), "rtpu"),
                               ("L", ("p", "t", "v", "x"), ("s", "u", "w", "y"), "qtsu")):
        acc = {}
        for sg, subs, keys in sep_terms(up, lo):
            # the V antisymmetry in its summed pair maps terms onto each other: r<->t for U, s<->u for L
            a, b = ("r", "t") if name == "U" else ("s", "u")
            facs = tuple(("G" if k[0] == "G" else "L", k[1], tuple(s[:k[1]]), tuple(s[k[1]:])) for s, k in zip(subs, keys))
            sw = lambda s: tuple(b if c == a else a if c == b else c for c in s)
            facs2 = tuple((n, r, sw(u), sw(l)) for n, r, u, l in facs)
            s1, k1 = mkno.canon(sg, facs); s2, k2 = mkno.canon(-sg, facs2)
            s, k = (s1, k1) if k1 <= k2 else (s2, k2)
            acc[k] = acc.get(k, 0) + s
        lst = []
        for k, s in acc.items():
            if s == 0: continue
            keys = [(n, r) for n, r, u, l in k]
            lst.append((s, vsub + "," + ",".join("".join(u) + "".join(l) for n, r, u, l in k) + "->pvxqwy", ["V"] + keys, cumulant_class(keys)))
        out[name] = lst
    return out


# ----------------------------------------------------------------------------------------------- the flow
class Rank3Flow:
    def __init__(self, h, V, N, device=dev):
        self.M = M = h.shape[0]; self.N = N; self.dev = device
        self.h = torch.as_tensor(h, dtype=C, device=device); self.V = torch.as_tensor(V, dtype=C, device=device)
        sh = {"h": (M,) * 2, "V": (M,) * 4, ("G", 1): (M,) * 2, ("L", 2): (M,) * 4, ("L", 3): (M,) * 6,
              ("G", 3): (M,) * 6, ("G", 4): (M,) * 8}
        mk = lambda e, keys: Path(e, [sh[k] for k in keys])
        self.sep = {k: [(sg, mk(",".join(s) + "->" + "".join(IDX[k][0]) + "".join(IDX[k][1]), ks), ks)
                        for sg, s, ks in sep_terms(*IDX[k])] for k in (2, 3, 4)}
        self.wick = [(c, mk(e, ks), ks) for c, e, ks in wick_compiled(3)]
        self.drift = [t for t in self.wick if ("G", 4) not in t[2]]
        self.cores = {n: [(s, mk(e, ks), ks, cl) for s, e, ks, cl in lst] for n, lst in core_terms().items()}
        self.coll_pref = 1j * 2 * TWO_BODY_PREFACTOR     # (i/2): two Wick terms per core image (derivation in the doc)

    # lower RDMs and cumulants from gamma_3
    def lower(self, g3):
        N = self.N
        g2 = torch.einsum("pvsqws->pvqw", g3) / (N - 2)
        g1 = torch.einsum("psqs->pq", g2) / (N - 1)
        tab = {("G", 1): g1}
        tab[("L", 2)] = g2 - self._sum(self.sep[2], tab)
        tab[("L", 3)] = g3 - self._sum(self.sep[3], tab)
        return g1, g2, tab

    @staticmethod
    def _sum(terms, tab, extra=None):
        tot = None
        for sg, P, keys in terms:
            x = P(*[tab[k] for k in keys])
            if tot is None: tot = sg * x
            else: tot.add_(x, alpha=sg)
        return tot

    def sep4(self, tab):
        return self._sum(self.sep[4], tab)

    def _ops(self, keys, tab):
        return [self.h if k == "h" else self.V if k == "V" else tab[k] for k in keys]

    def rate_wick(self, tabG):
        """Compiled Wick rank-3 rate for given gamma_3, gamma_4 (exact or reconstructed)."""
        tot = None
        for c, P, keys in self.wick:
            x = P(*self._ops(keys, tabG))
            if tot is None: tot = c * x
            else: tot.add_(x, alpha=c)
        return tot

    def rate2(self, g2, g3):
        """Rank-2 Wick rate (exact given gamma_2, gamma_3); used only as a consistency check."""
        if not hasattr(self, "_w2"):
            sh = {"h": (self.M,) * 2, "V": (self.M,) * 4, ("G", 2): (self.M,) * 4, ("G", 3): (self.M,) * 6}
            self._w2 = [(c, Path(e, [sh[k] for k in ks]), ks) for c, e, ks in wick_compiled(2)]
        tot = 0
        for c, P, keys in self._w2:
            tot = tot + c * P(*self._ops(keys, {("G", 2): g2, ("G", 3): g3}))
        return tot

    def rate_naive(self, g3):
        g1, g2, tab = self.lower(g3)
        g4 = self.sep4(tab)
        return self.rate_wick({("G", 3): g3, ("G", 4): g4})

    def drift_core(self, g3, hermitian=False):
        """Drift in core form (derived in the doc, checked against the 18-term Wick list in validate):
            one-body: the 6 h-terms of the Wick list (O(M^7));
            two-body: (i/2) ( A2_up W - A2_lo Wl ),  W[p,v,x,q,w,y] = sum_{rt} V[r,t,p,v] g3[r,t,x,q,w,y],
                      Wl[p,v,x,q,w,y] = sum_{su} V[q,w,s,u] g3[p,v,x,s,u,y]  (= W^dagger for Hermitian g3),
            (A2_up W)[pvx] = W[p,v,x] - W[p,x,v] + W[v,x,p],  (A2_lo Wl)[qwy] = Wl[q,w,y] - Wl[q,y,w] + Wl[w,y,q]."""
        M = self.M
        tot = None
        for c, P, keys in self.drift:
            if keys[0] != "h": continue
            x = P(*self._ops(keys, {("G", 3): g3}))
            if tot is None: tot = c * x
            else: tot.add_(x, alpha=c)
        W = torch.einsum("rtpv,rtxqwy->pvxqwy", self.V, g3)
        Wl = W.reshape(M ** 3, M ** 3).conj().T.reshape((M,) * 6) if hermitian else torch.einsum("qwsu,pvxsuy->pvxqwy", self.V, g3)
        # W.permute(0,2,1)[p,v,x] = W[p,x,v];  W.permute(2,0,1)[p,v,x] = W[v,x,p]
        AW = W - W.permute(0, 2, 1, 3, 4, 5) + W.permute(2, 0, 1, 3, 4, 5)
        AWl = Wl - Wl.permute(0, 1, 2, 3, 5, 4) + Wl.permute(0, 1, 2, 5, 3, 4)
        return tot + self.coll_pref * (AW - AWl)

    def drift_rate(self, g3):
        tot = None
        for c, P, keys in self.drift:
            x = P(*self._ops(keys, {("G", 3): g3}))
            if tot is None: tot = c * x
            else: tot.add_(x, alpha=c)
        return tot

    def cores_of(self, tab, classes=None, hermitian=False):
        """U and L.  hermitian=True uses L = U^dagger (valid when gamma_3 is Hermitian; checked in validate)."""
        out = {}
        for n, lst in self.cores.items():
            if hermitian and n == "L":
                M = self.M; out["L"] = out["U"].reshape(M ** 3, M ** 3).conj().T.reshape((M,) * 6); continue
            tot = torch.zeros((self.M,) * 6, dtype=C, device=self.dev)
            for s, P, keys, cl in lst:
                if classes is not None and cl not in classes: continue
                tot.add_(P(*self._ops(keys, tab)), alpha=s)
            out[n] = tot
        return out

    @staticmethod
    def antisym_cores(U, L):
        # torch: Y = U.permute(perm) has Y[i_0,i_1,i_2] = U[j] with j[perm[d]] = i_d, so
        # U.permute(1,0,2)[p,v,x] = U[v,p,x] and U.permute(1,2,0)[p,v,x] = U[x,p,v]  (checked term by term vs Wick)
        AU = U - U.permute(1, 0, 2, 3, 4, 5) + U.permute(1, 2, 0, 3, 4, 5)
        AL = L - L.permute(0, 1, 2, 4, 3, 5) + L.permute(0, 1, 2, 4, 5, 3)
        return AU - AL

    def collision_fact(self, tab, classes=None, hermitian=False):
        c = self.cores_of(tab, classes, hermitian)
        return self.coll_pref * self.antisym_cores(c["U"], c["L"])

    def rate_fact(self, g3):
        g1, g2, tab = self.lower(g3)
        return self.drift_rate(g3) + self.collision_fact(tab)

    def rate_herm(self, g3):
        """rate_fact with L = U^dagger, Wl = W^dagger and the drift in core form; for Hermitian gamma_3."""
        g1, g2, tab = self.lower(g3)
        return self.drift_core(g3, hermitian=True) + self.collision_fact(tab, hermitian=True)

    def graphed(self, fn_name="rate_herm"):
        """CUDA-graph capture of a rate function (removes the per-kernel launch overhead; shapes are static)."""
        fn = getattr(self, fn_name); M = self.M
        static_in = torch.zeros((M,) * 6, dtype=C, device=self.dev)
        s = torch.cuda.Stream(); s.wait_stream(torch.cuda.current_stream())
        with torch.cuda.stream(s):
            for _ in range(2): fn(static_in)                 # warm-up outside the graph
        torch.cuda.current_stream().wait_stream(s)
        g = torch.cuda.CUDAGraph()
        with torch.cuda.graph(g): static_out = fn(static_in)
        def run(g3):
            static_in.copy_(g3); g.replay(); return static_out.clone()
        return run


# ----------------------------------------------------------------------------------------------- exact machinery
def fock_annihilators(M, device=dev):
    """Dense a_p on the full Fock space (2^M), same sign convention as qdiss.eom.fullci.aa."""
    dim = 1 << M; A = np.zeros((M, dim, dim))
    for p in range(M):
        bit = 1 << p
        for s in range(dim):
            if s & bit: A[p, s ^ bit, s] = (-1.0) ** bin(s & (bit - 1)).count("1")
    return torch.as_tensor(A, dtype=C, device=device)


def rdms_of_rho(rho, dets, M, ks, Afock):
    """k-RDMs (k in ks) of a Hermitian sector operator rho (any sign) by eigen-ensemble, on the GPU.
    gamma_k[P;Q] = sum_i w_i <a_P psi_i | a_Q psi_i>, a_P = a_{pk}..a_{p1} (as qdiss.eom.fullci.rdm)."""
    w, U = np.linalg.eigh(0.5 * (rho + rho.conj().T)); keep = np.abs(w) > 1e-13
    w, U = w[keep], U[:, keep]
    Psi = torch.zeros((1 << M, len(w)), dtype=C, device=Afock.device); Psi[dets] = torch.as_tensor(U, dtype=C, device=Afock.device)
    wt = torch.as_tensor(w, dtype=C, device=Afock.device)
    X = Psi[None]; out = {}
    for k in range(1, max(ks) + 1):
        X = torch.einsum("pab,Pbi->Ppai", Afock, X).reshape(M ** k, 1 << M, len(w))
        if k in ks:
            Xf = X.reshape(M ** k, -1)
            out[k] = ((Xf.conj() * wt.repeat(1 << M)[None, :]) @ Xf.T).reshape((M,) * (2 * k))
    return out


def system(which):
    import commutator_structure as cs
    from molecular_2rdm import build_H_sector, molecule, sector
    atom, N, spin = {"H4": cs.H4, "H3": cs.H3}[which]
    mol, mf, M, h, V, enuc = molecule(atom, "sto-3g", 0, spin); dets = sector(M, N)
    Hs = build_H_sector(h, V, M, dets); es, Ue = np.linalg.eigh(Hs)
    Mu = cs.sector_operator(cs.dipole(mol, mf, M), M, dets)
    return dict(M=M, N=N, h=h, V=V, dets=dets, Hs=Hs, es=es, Ue=Ue, Mu=Mu, mu1=cs.dipole(mol, mf, M))


def states(S, kT=0.5, kick=0.3):
    es, Ue = S["es"], S["Ue"]
    Uk = sla.expm(-1j * kick * S["Mu"])
    gs = np.outer(Ue[:, 0], Ue[:, 0].conj())
    w = np.exp(-(es - es[0]) / kT); w /= w.sum(); gib = (Ue * w) @ Ue.conj().T
    return {"ground (pure)": gs, "kicked ground (pure)": Uk @ gs @ Uk.conj().T,
            "Gibbs kT=%.2f (mixed)" % kT: gib, "kicked Gibbs kT=%.2f (mixed)" % kT: Uk @ gib @ Uk.conj().T}


nrm = lambda a: float(torch.linalg.norm(a))


# ----------------------------------------------------------------------------------------------- numpy reference
def reference_rate(g3n, h, V, N, M):
    """Same code path as the scratch reference flow(3, .): contraction, mkno sep on numpy, qdiss.eom.wick.gamma_dot."""
    g2 = np.einsum("pvsqws->pvqw", g3n) / (N - 2); g1 = np.einsum("psqs->pq", g2) / (N - 1)
    def sep(k, tab):
        up, lo = IDX[k]; out = "".join(up) + "".join(lo); tot = 0
        for sg, f in mkno.gamma_to_cumulants(up, lo):
            keys = [(n, r) for n, r, u, l in f]
            if ("L", k) in keys: continue
            tot = tot + sg * np.einsum(",".join("".join(u) + "".join(l) for n, r, u, l in f) + "->" + out, *[tab[x] for x in keys], optimize=True)
        return tot
    tab = {("G", 1): g1}; tab[("L", 2)] = g2 - sep(2, tab); tab[("L", 3)] = g3n - sep(3, tab)
    g4 = sep(4, tab)
    return wick.gamma_dot(3, h, V, {("D", 1): np.eye(M, dtype=complex), ("G", 1): g1, ("G", 2): g2, ("G", 3): g3n, ("G", 4): g4}, M)


# ----------------------------------------------------------------------------------------------- validate
def validate():
    torch.cuda.synchronize() if dev.type == "cuda" else None
    from bath_contract import rdm_of_rho
    for which in ("H4", "H3"):
        S = system(which); M, N, h, V, dets = S["M"], S["N"], S["h"], S["V"], S["dets"]
        print("\n==================== %s  M=%d N=%d  (sector dim %d)" % (which, M, N, len(dets)), flush=True)
        F = Rank3Flow(h, V, N); A = fock_annihilators(M)
        if which == "H4":
            from collections import Counter
            print("term counts: sep_4 = %d terms (+1 lambda_4 dropped) by class %s" % (len(F.sep[4]), dict(Counter(cumulant_class(k) for _, _, k in F.sep[4]))))
            print("Wick rank-3: %d terms (%d drift: one-body h and V on gamma_3; %d collision with gamma_4)" % (len(F.wick), len(F.drift), len(F.wick) - len(F.drift)))
            for n in ("U", "L"):
                cl = Counter(t[3] for t in F.cores[n]); sc = Counter((t[3], t[1].scaling) for t in F.cores[n])
                print("core %s after V-antisymmetry reduction: %d terms %s; max index count per pairwise step (= M^k time) %s"
                      % (n, len(F.cores[n]), dict(cl), dict(sc)))
        for lab, rho in states(S).items():
            G = rdms_of_rho(rho, dets, M, (1, 2, 3, 4), A)
            rdot = -1j * (S["Hs"] @ rho - rho @ S["Hs"])
            G3dot = rdms_of_rho(rdot, dets, M, (3,), A)[3]
            print("\n--- %s" % lab)
            # conventions: GPU rdm vs fullci-based rdm_of_rho (k <= 3), contraction
            if "kicked Gibbs" in lab:
                d = max(np.abs(G[k].cpu().numpy() - rdm_of_rho(rho, dets, M, k)).max() for k in (1, 2, 3))
                print("GPU rdm vs fullci rdm_of_rho (k=1..3): %.1e" % d)
            print("contraction: |Tr_4 g4/(N-3) - g3| %s  |Tr_3 g3/(N-2) - g2| %.1e  |Tr_2 g2/(N-1) - g1| %.1e"
                  % ("n/a (N=3)" if N == 3 else "%.1e" % nrm(torch.einsum("pvxsqwys->pvxqwy", G[4]) / (N - 3) - G[3]),
                     nrm(torch.einsum("pvsqws->pvqw", G[3]) / (N - 2) - G[2]), nrm(torch.einsum("psqs->pq", G[2]) / (N - 1) - G[1])))
            # exact-moment check of the compiled term list: Wick rate with EXACT gamma_3, gamma_4 vs exact d/dt gamma_3
            ex = F.rate_wick({("G", 3): G[3], ("G", 4): G[4]})
            # stationary states have zero exact rate (and at N = 3 also zero drift): quote relative errors against
            # scale = max(|exact rate|, |drift|, |closed rate|)
            scale = max(nrm(G3dot), nrm(F.drift_rate(G[3])), nrm(F.rate_fact(G[3])))
            print("compiled Wick rank-3 with exact gamma_4 vs exact rho-level d/dt gamma_3: abs %.1e, rel to scale %.1e  (|rate| %.3e, scale %.3f)" % (nrm(ex - G3dot), nrm(ex - G3dot) / scale, nrm(G3dot), scale))
            # the collision in core form, exact gamma_4 (validates the core derivation independent of the closure)
            g1, g2, tab = F.lower(G[3])
            Ue_ = torch.einsum("rtpu,rtvxquwy->pvxqwy", F.V, G[4]); Le_ = torch.einsum("qtsu,ptvxsuwy->pvxqwy", F.V, G[4])
            coll_core = F.coll_pref * F.antisym_cores(Ue_, Le_)
            coll_wick = ex - F.drift_rate(G[3])
            print("core form (i/2)(A_up U - A_lo L) vs Wick collision, exact gamma_4: %.1e ; L = U^dagger: %.1e ; |drift| %.3f |collision| %.3f"
                  % (nrm(coll_core - coll_wick) / max(nrm(coll_wick), 1e-300), nrm(Le_ - Ue_.reshape(M ** 3, M ** 3).conj().T.reshape((M,) * 6)), nrm(F.drift_rate(G[3])), nrm(coll_wick)))
            print("drift core form vs 18-term Wick drift: generic %.1e  hermitian %.1e"
                  % (nrm(F.drift_core(G[3]) - F.drift_rate(G[3])) / scale, nrm(F.drift_core(G[3], True) - F.drift_rate(G[3])) / scale))
            # closed rates
            t0 = time.time(); rn = F.rate_naive(G[3]); torch.cuda.synchronize(); tn = time.time() - t0
            t0 = time.time(); rf = F.rate_fact(G[3]); torch.cuda.synchronize(); tf = time.time() - t0
            t0 = time.time(); rr = reference_rate(G[3].cpu().numpy(), h, V, N, M); tr = time.time() - t0
            rrt = torch.as_tensor(rr, dtype=C, device=dev)
            rh = F.rate_herm(G[3])
            print("closed rate: |naive - numpy ref| %.1e  |fact - numpy ref| %.1e  |herm - numpy ref| %.1e (relative to scale; |closed rate| %.3e)   [ref %.1fs, naive %.3fs, fact %.3fs, first call]"
                  % (nrm(rn - rrt) / scale, nrm(rf - rrt) / scale, nrm(rh - rrt) / scale, nrm(rrt), tr, tn, tf))
            # what lambda_4 = 0 does
            l4 = G[4] - F.sep4(tab)
            print("lambda_4 = 0 truncation: |lambda_4| %.4f  |sep_4| %.4f  |g4| %.4f | rate error |closed - exact| = %.3e  (%s)"
                  % (nrm(l4), nrm(F.sep4(tab)), nrm(G[4]), nrm(rf - G3dot),
                     "stationary state: spurious rate; |drift| %.3e" % nrm(F.drift_rate(G[3])) if nrm(G3dot) < 1e-10 else "relative to |exact rate| %.3e" % (nrm(rf - G3dot) / nrm(G3dot))))
            # contraction consistency of the RATE: (Tr_3 closed rate)/(N-2) vs the rank-2 Wick rate, which is EXACT given gamma_3
            r2 = F.rate2(g2, G[3]); c2 = torch.einsum("pvsqws->pvqw", rf) / (N - 2)
            print("rate contraction defect: |Tr_3(closed rate)/(N-2) - Wick_2(gamma_2, gamma_3)| = %.3e  (|exact d/dt gamma_2| %.3e)"
                  % (nrm(c2 - r2), nrm(torch.einsum("pvsqws->pvqw", G3dot) / (N - 2))))
            s4 = F.sep4(tab)
            tr4 = torch.einsum("pvxsqwys->pvxqwy", s4)
            print("contraction consistency of sep_4: |Tr_4 sep_4 - (N-3) g3| / |g3| = %.3e" % (nrm(tr4 - (N - 3) * G[3]) / nrm(G[3])))
            # trace of the closed rate
            print("trace of closed rate: d/dt Tr g3 = %.1e ; Hermiticity of closed rate %.1e"
                  % (abs(complex(torch.einsum("pvxpvx->", rf))), nrm(rf - rf.reshape(M ** 3, M ** 3).conj().T.reshape((M,) * 6))))
            # per-class contribution of the collision
            parts = {cl: nrm(F.collision_fact(tab, (cl,))) for cl in ("g1^4", "g1^2 l2", "l2 l2", "g1 l3")}
            print("collision by class (norms): " + "  ".join("%s %.4f" % kv for kv in parts.items()))
            del G, G3dot, ex, r2, c2, rh, Ue_, Le_, coll_core, coll_wick, rn, rf, rrt, l4, s4, tr4; torch.cuda.empty_cache()


# ----------------------------------------------------------------------------------------------- bench
def random_inputs(M, N, seed=0):
    from qdiss.eom.hamiltonian import random_h, random_V
    rng = np.random.default_rng(seed)
    h = random_h(M, rng); V = random_V(M, rng)
    B = torch.as_tensor(rng.normal(size=(M,) * 6) + 1j * rng.normal(size=(M,) * 6), dtype=C, device=dev) * 1e-2
    g = torch.zeros_like(B)
    for pu in itertools.permutations(range(3)):
        su = round(np.linalg.det(np.eye(3)[list(pu)]))
        for pl in itertools.permutations(range(3)):
            sl = round(np.linalg.det(np.eye(3)[list(pl)]))
            g += su * sl * B.permute(*pu, *[3 + i for i in pl])
    g = 0.5 * (g + g.reshape(M ** 3, M ** 3).conj().T.reshape((M,) * 6))
    return h, V, g


def bench(Ms):
    for M in Ms:
        N = 4 if M == 8 else M // 2
        h, V, g3 = random_inputs(M, N)
        F = Rank3Flow(h, V, N)
        variants = [("fact", F.rate_fact), ("herm", F.rate_herm)]
        try: variants.append(("graph", F.graphed("rate_herm")))
        except Exception as e: print("      CUDA graph capture failed: %s" % e)
        variants.append(("naive", F.rate_naive))
        for name, fn in variants:
            try:
                torch.cuda.empty_cache(); torch.cuda.reset_peak_memory_stats(); base = torch.cuda.memory_allocated()
                r = fn(g3); torch.cuda.synchronize()
                ts = []
                for _ in range(3 if M <= 10 else 2):
                    t0 = time.time(); r = fn(g3); torch.cuda.synchronize(); ts.append(time.time() - t0)
                peak = (torch.cuda.max_memory_allocated() - base) / 2 ** 30
                print("M=%2d %-5s  %.4f s/rate  (min of %d)  peak extra GPU memory %.2f GiB" % (M, name, min(ts), len(ts), peak), flush=True)
                if name == "fact": rf = r
                else: print("      |%s - fact|/|fact| = %.1e" % (name, nrm(rf - r) / nrm(rf)), flush=True)
                del r
            except torch.cuda.OutOfMemoryError as e:
                print("M=%2d %-5s  OUT OF MEMORY (%s)" % (M, name, str(e).split(".")[0]), flush=True)
            torch.cuda.empty_cache()
        # where the factorised time goes
        g1, g2, tab = F.lower(g3); torch.cuda.synchronize()
        out = []
        for lab, fn in (("lower+lambdas", lambda: F.lower(g3)), ("drift", lambda: F.drift_rate(g3))) + tuple(
                (cl, (lambda c=cl: F.collision_fact(tab, (c,)))) for cl in ("g1^4", "g1^2 l2", "l2 l2", "g1 l3")):
            fn(); torch.cuda.synchronize(); t0 = time.time(); fn(); torch.cuda.synchronize(); out.append("%s %.4f" % (lab, time.time() - t0))
        print("      fact breakdown (s): " + "  ".join(out), flush=True)
        del F; torch.cuda.empty_cache()


# ----------------------------------------------------------------------------------------------- propagate
def mats(g2, g3, M):
    P = list(itertools.combinations(range(M), 2)); T = list(itertools.combinations(range(M), 3))
    pi = torch.tensor(P, device=g2.device); ti = torch.tensor(T, device=g3.device)
    D = g2[pi[:, 0][:, None], pi[:, 1][:, None], pi[:, 0][None], pi[:, 1][None]]
    D3 = g3[ti[:, 0][:, None], ti[:, 1][:, None], ti[:, 2][:, None], ti[:, 0][None], ti[:, 1][None], ti[:, 2][None]]
    ev = lambda X: float(np.linalg.eigvalsh(0.5 * (X + X.conj().T).cpu().numpy()).min()) if torch.isfinite(X).all() else float("nan")
    return ev(D), ev(D3)


_PERMS = [(p, round(np.linalg.det(np.eye(3)[list(p)]))) for p in itertools.permutations(range(3))]


def sym_project(g3):
    """Orthogonal projector onto Hermitian tensors antisymmetric in (p,v,x) and in (q,w,y): the space on which the
    rank-3 EOM is defined.  Identity on every N-representable gamma_3; changes no closure term.  Needed because the
    closed rate, extended off this space, has an unstable non-antisymmetric mode (growth ~3.3/a.u., seeded by round-off)."""
    M = g3.shape[0]
    a = sum(s * g3.permute(*p, 3, 4, 5) for p, s in _PERMS) / 6
    a = sum(s * a.permute(0, 1, 2, *[3 + i for i in p]) for p, s in _PERMS) / 6
    return 0.5 * (a + a.reshape(M ** 3, M ** 3).conj().T.reshape((M,) * 6))


def propagate(T_end, dt, which_states=None, out_every=1.0, impl="graph", project=True):
    S = system("H4"); M, N, h, V, dets, es, Ue = S["M"], S["N"], S["h"], S["V"], S["dets"], S["es"], S["Ue"]
    F = Rank3Flow(h, V, N); A = fock_annihilators(M)
    rate = {"fact": F.rate_fact, "naive": F.rate_naive, "herm": F.rate_herm}.get(impl) or F.graphed("rate_herm")
    hT, VT = F.h, F.V
    energy = lambda g1, g2: float((torch.einsum("pq,pq->", hT, g1) + 0.25 * torch.einsum("pvqw,pvqw->", VT, g2)).real)
    st = states(S)
    rows = {}
    for lab in (which_states or ("kicked ground (pure)", "kicked Gibbs kT=0.50 (mixed)")):
        rho0 = st[lab]; G0 = rdms_of_rho(rho0, dets, M, (1, 2, 3), A)
        Eex = float(np.real(np.trace(S["Hs"] @ rho0)))
        g3 = G0[3].clone(); nsteps = int(round(T_end / dt)); nout = int(round(out_every / dt))
        print("\n=== closed rank-3 flow (%s), RK4 dt=%.3f, %s | exact E = %.6f, Tr g3 = %d" % (impl, dt, lab, Eex, N * (N - 1) * (N - 2)), flush=True)
        print("  %6s | %9s %9s | %9s %9s | %9s %9s | %9s %9s | %8s" % ("t", "Tr g3-24", "E-E_ex", "relF g2", "relF g3", "minD", "minD ex", "minD3", "minD3 ex", "|g3|"), flush=True)
        t0 = time.time(); rec = []; maxproj = 0.0
        for k in range(nsteps + 1):
            if k % nout == 0:
                t = k * dt; ph = np.exp(-1j * es * t); Ut = (Ue * ph) @ Ue.conj().T
                Gx = rdms_of_rho(Ut @ rho0 @ Ut.conj().T, dets, M, (1, 2, 3), A)
                g2 = torch.einsum("pvsqws->pvqw", g3) / (N - 2); g1 = torch.einsum("psqs->pq", g2) / (N - 1)
                mD, mD3 = mats(g2, g3, M); xD, xD3 = mats(Gx[2], Gx[3], M)
                row = (t, float(torch.einsum("pvxpvx->", g3).real) - N * (N - 1) * (N - 2), energy(g1, g2) - Eex,
                       nrm(g2 - Gx[2]) / nrm(Gx[2]), nrm(g3 - Gx[3]) / nrm(Gx[3]), mD, xD, mD3, xD3, nrm(g3))
                rec.append(row)
                print("  %6.2f | %+.2e %+.2e | %.3e %.3e | %+.2e %+.2e | %+.2e %+.2e | %8.4f" % row, flush=True)
                if not np.isfinite(row[-1]) or row[-1] > 10 * rec[0][-1]: print("  DIVERGED"); break
            if k < nsteps:
                k1 = rate(g3); k2 = rate(g3 + 0.5 * dt * k1); k3 = rate(g3 + 0.5 * dt * k2); k4 = rate(g3 + dt * k3)
                g3 = g3 + (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
                if project:
                    gp = sym_project(g3)
                    if k % nout == 0: maxproj = max(maxproj, nrm(gp - g3))
                    g3 = gp
        el = time.time() - t0
        print("  (%.0f s wall, %.4f s per rate evaluation incl. diagnostics; symmetry projection %s, largest |P g3 - g3| removed at a sampled step %.1e)"
              % (el, el / max(1, 4 * nsteps), "ON" if project else "OFF", maxproj), flush=True)
        rows[lab] = np.array(rec)
    return rows


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "validate"
    if mode == "validate": validate()
    elif mode == "bench": bench([int(x) for x in sys.argv[2:]] or [8])
    elif mode == "prop":
        T_end = float(sys.argv[2]) if len(sys.argv) > 2 else 20.0; dt = float(sys.argv[3]) if len(sys.argv) > 3 else 0.02
        out = sys.argv[4] if len(sys.argv) > 4 else None
        which = {"pure": ("kicked ground (pure)",), "thermal": ("kicked Gibbs kT=0.50 (mixed)",)}.get(sys.argv[5] if len(sys.argv) > 5 else "", None)
        rows = propagate(T_end, dt, which_states=which, project=os.environ.get("RANK3_PROJECT", "1") == "1")
        if out: np.save(out, rows, allow_pickle=True)
