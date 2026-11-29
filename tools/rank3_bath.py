#!/usr/bin/env python3
r"""Closed RANK-3 flow WITH the one-body Davies bath (lambda_4 = 0 in both parts), on the GPU.  Run from the repo root.

EQUATION PROPAGATED
    d/dt gamma_3 = H-part  (tools/rank3_flow.py: drift + collision, gamma_4 -> sep_4)
                 + Diss_3[R; gamma_3, gamma_4 -> sep_4]          (qdiss.eom.dissipator.terms(3): 27 g3 + 12 g4 terms)
Bath: D[rho] = sum_j ( L_j rho L_j^dag - 1/2 {L_j^dag L_j, rho} ), L_j one-body, secular in the eigenbasis of the
INSTANTANEOUS f = h + W[gamma_1], f[p,q] = h[p,q] + sum_rs V[p,r,q,s] gamma_1[r,s]  ("Davies-in-f", exact-within-A3);
Ohmic J(w) = eta w exp(-w), kT = 0.5, couplings A1 = x-dipole + 3 random symmetric (rng seed 3), as tools/thermalize.py.
All jumps enter through R[a,b,c,d] = sum_j g_j conj(l^j[a,b]) l^j[c,d] (spin-orbital basis).
STATE VARIABLE: gamma_3, stored PACKED as the Hermitian triple matrix Y[I,J] = gamma_3[p,v,x,q,w,y] over sorted
triples I = (p<v<x), J = (q<w<y) (56 x 56 at M = 8): antisymmetry is structural.  Trace: Tr gamma_3 = 6 tr Y = 24.
gamma_2, gamma_1, lambda_2, lambda_3 by contraction as in rank3_flow.py.

THE g4 PART OF THE DISSIPATOR IN CORE FORM.  Each of the 12 gamma_4 terms has exactly one R index equal to an
output index (the R "slot" s in {a,b,c,d}) and three R indices summed against gamma_4.  Per slot one core
    K_s[o; U..; L..] = sum (R with o in slot s) x gamma_4[summed ket.., U..; summed bra.., L..]
and each term is (coef) x (sign of the gamma_4 reordering) x an index relabelling of K_s.  Because
conj(R[a,b,c,d]) = R[c,d,a,b] and gamma_4 is Hermitian, slots (c, b) are the Hermitian conjugates of slots (a, d):
Diss_g4 = Y4 + Y4^dagger with Y4 the slot-c and slot-b terms only (checked in validate).  gamma_4 -> sep_4 is
substituted term by term into K_c, K_b (130 terms each) and contracted pairwise: O(M^8) time, O(M^6) memory.

MODES
  validate      Fock-space checks, closure error of Diss_3, timing
  fixedpoint    Newton (packed Hermitian coordinates, trace pinned) at eta = 5e-4, Jacobian, lines vs exact sticks
  run T dt      kicked run from the fixed point (writes results/rank3_kicked_*.npz checkpoints)
"""
import sys, os, time, itertools
os.environ.setdefault("BATH_ETA", "5e-4")
import numpy as np, scipy.linalg as sla, torch
sys.path.insert(0, "."); sys.path.insert(0, "tools")
import rank3_flow as r3
from rank3_flow import Path, sep_terms, dev, C, nrm
from qdiss.eom import dissipator
from qdiss.symbolic import mkno
import bath_reference as br
from bath_reference import gamma_rate, TOL

KT = 0.5
OUT6 = "pvxqwy"


# ----------------------------------------------------------------------------------------------- jumps -> R
def R_of_f(f, A1, kT, M, Ae_cache=None):
    """Vectorised, identical to bath_rank2.davies_onebody's R (same secular grouping, rate at the group-mean gap)."""
    eps, U = np.linalg.eigh(f)
    gaps = (eps[None, :] - eps[:, None]).reshape(-1)
    order = np.argsort(gaps); lab = np.empty(len(gaps), dtype=int); g = 0; first = gaps[order[0]]; lab[order[0]] = 0
    for i in order[1:]:
        if abs(gaps[i] - first) < TOL: lab[i] = g
        else: g += 1; first = gaps[i]; lab[i] = g
    ng = g + 1
    wmean = np.bincount(lab, weights=gaps, minlength=ng) / np.bincount(lab, minlength=ng)
    rate = np.array([gamma_rate(w, kT) for w in wmean])
    same = (lab[:, None] == lab[None, :]) * rate[lab][:, None]           # [ab, cd]
    Re = 0
    for A in A1:
        Ae = (U.conj().T @ A @ U).reshape(-1)
        Re = Re + (Ae.conj()[:, None] * Ae[None, :]) * same
    Re = Re.reshape((M,) * 4)
    return np.einsum("pa,qb,rc,sd,abcd->pqrs", U.conj(), U, U, U.conj(), Re, optimize=True)


# ----------------------------------------------------------------------------------------------- dissipator terms
def compile_g3_terms(M):
    tl, up, lo = dissipator.terms(3)
    sh = {"R": (M,) * 4, ("G", 3): (M,) * 6, "I": (M,) * 2}
    out = []
    for coef, deltas, g in tl:
        if g is None or g[1] != 3: continue
        rep = dissipator._sub(deltas); r = lambda i: rep.get(i, i)
        subs, keys = ["".join(r(i) for i in "abcd")], ["R"]
        _, m, cre, ann = g; subs.append("".join(r(i) for i in cre) + "".join(r(i) for i in ann)); keys.append(("G", 3))
        for o in OUT6:
            if r(o) != o: subs.append(o + r(o)); keys.append("I")
        e = ",".join(subs) + "->" + OUT6
        out.append((coef, Path(e, [sh[k] for k in keys]), keys, e))
    return out


def g4_slot_terms():
    """{slot: dict(core_R, core_up, core_lo, core_out, terms=[(coef*sign, einsum core->out)])}"""
    tl, up, lo = dissipator.terms(3)
    slots = {}
    for coef, deltas, g in tl:
        if g is None or g[1] != 4: continue
        assert len(deltas) == 1
        _, _, (i,), (j,) = deltas[0]
        Rl, o = (i, j) if i in "abcd" else (j, i)
        s = "abcd".index(Rl)
        _, _, cre, ann = g
        su = [c for c in cre if c in "abcd"]; ou = [c for c in cre if c not in "abcd"]
        sl = [c for c in ann if c in "abcd"]; ol = [c for c in ann if c not in "abcd"]
        if s not in slots:
            Ul, Ll = "efg"[:len(ou)], "hij"[:len(ol)]
            slots[s] = dict(su=su, sl=sl, Ul=Ul, Ll=Ll, core_R="abcd".replace(Rl, "z"),
                            core_up="".join(su) + Ul, core_lo="".join(sl) + Ll, core_out="z" + Ul + Ll, terms=[])
        sp = slots[s]
        assert sorted(su) == sorted(sp["su"]) and sorted(sl) == sorted(sp["sl"])
        tu = list(sp["su"]) + ou; tlo = list(sp["sl"]) + ol
        sgn = mkno.perm_sign([tu.index(c) for c in cre])[0] * mkno.perm_sign([tlo.index(c) for c in ann])[0]
        sp["terms"].append((coef * sgn, o + "".join(ou) + "".join(ol) + "->" + OUT6))
    return slots


class Rank3Bath:
    def __init__(self, M, slots_used=(2, 1)):
        self.M = M
        self.g3terms = compile_g3_terms(M)
        self.slots = g4_slot_terms(); self.slots_used = slots_used
        sh = {"R": (M,) * 4, ("G", 1): (M,) * 2, ("L", 2): (M,) * 4, ("L", 3): (M,) * 6}
        for s, sp in self.slots.items():
            sp["sep"] = []
            for sg, subs, keys in self._reduced_sep(sp):
                e = sp["core_R"] + "," + ",".join(subs) + "->" + sp["core_out"]
                sp["sep"].append((sg, Path(e, [sh["R"]] + [sh[k] for k in keys]), keys))
            # output antisymmetriser A = (1/|G|) sum_g sgn(g) g over the core's free ket letters and free bra letters
            nU, nL = len(sp["Ul"]), len(sp["Ll"]); perms = []
            for pu in itertools.permutations(range(nU)):
                for pl in itertools.permutations(range(nL)):
                    sg = mkno.perm_sign(pu)[0] * mkno.perm_sign(pl)[0]
                    perms.append((sg, (0,) + tuple(1 + i for i in pu) + tuple(1 + nU + i for i in pl)))
            sp["asym"] = perms
        self.reduced = True
        self.I = torch.eye(M, dtype=C, device=dev)

    @staticmethod
    def _reduced_sep(sp):
        """sep_4 terms of the core modulo relabelling of the free (output) ket letters and bra letters: the core is
        antisymmetric in them, so K = A( sum_orbits c_orbit x representative ), A the normalised antisymmetriser
        (derivation in docs/RANK3-PROPAGATION.md, checked against the unreduced sum in validate)."""
        Ul, Ll = sp["Ul"], sp["Ll"]; acc = {}
        G = [(mkno.perm_sign(pu)[0] * mkno.perm_sign(pl)[0], dict(zip(Ul + Ll, "".join(Ul[i] for i in pu) + "".join(Ll[i] for i in pl))))
             for pu in itertools.permutations(range(len(Ul))) for pl in itertools.permutations(range(len(Ll)))]
        for sg, subs, keys in sep_terms(tuple(sp["core_up"]), tuple(sp["core_lo"])):
            facs = tuple(("G" if k[0] == "G" else "L", k[1], tuple(x[:k[1]]), tuple(x[k[1]:])) for x, k in zip(subs, keys))
            best = None
            for gs, mp in G:
                rl = lambda t: tuple(mp.get(c, c) for c in t)
                s2, key = mkno.canon(sg, tuple((n, r, rl(u), rl(l)) for n, r, u, l in facs))
                if best is None or key < best[1]: best = (s2 * gs, key)
            acc[best[1]] = acc.get(best[1], 0) + best[0]
        out = []
        for key, c in acc.items():
            if c == 0: continue
            out.append((c, ["".join(u) + "".join(l) for n, r, u, l in key], [(n, r) for n, r, u, l in key]))
        return out

    def g3_part(self, R, g3):
        tot = None
        for c, P, keys, e in self.g3terms:
            x = P(*[R if k == "R" else self.I if k == "I" else g3 for k in keys])
            if tot is None: tot = c * x
            else: tot.add_(x, alpha=c)
        return tot

    def core(self, s, R, g4=None, tab=None):
        sp = self.slots[s]
        if g4 is not None:
            return torch.einsum(sp["core_R"] + "," + sp["core_up"] + sp["core_lo"] + "->" + sp["core_out"], R, g4)
        tot = None
        for sg, P, keys in sp["sep"]:
            x = P(R, *[tab[k] for k in keys])
            if tot is None: tot = sg * x
            else: tot.add_(x, alpha=sg)
        out = None
        for sg, perm in sp["asym"]:
            y = tot.permute(*perm)
            out = sg * y if out is None else out.add_(y, alpha=sg)
        return out / len(sp["asym"])

    def g4_part(self, R, g4=None, tab=None, slots=None):
        tot = 0
        for s in (slots if slots is not None else self.slots):
            K = self.core(s, R, g4, tab)
            for c, e in self.slots[s]["terms"]:
                tot = tot + c * torch.einsum(e, K)
        return tot

    def rate(self, R, g3, g4=None, tab=None, hermitian=True):
        if hermitian:
            M = self.M; Y = self.g4_part(R, g4, tab, self.slots_used)
            return self.g3_part(R, g3) + Y + Y.reshape(M ** 3, M ** 3).conj().T.reshape((M,) * 6)
        return self.g3_part(R, g3) + self.g4_part(R, g4, tab)


# ----------------------------------------------------------------------------------------------- packed triples
class Packer:
    def __init__(self, M, k=3):
        self.M, self.k = M, k
        Tr = list(itertools.combinations(range(M), k)); self.nT = nT = len(Tr)
        idx = np.zeros((M,) * k, dtype=np.int64); sg = np.zeros((M,) * k)
        for I, t in enumerate(Tr):
            for perm in itertools.permutations(range(k)):
                idx[tuple(t[i] for i in perm)] = I; sg[tuple(t[i] for i in perm)] = np.linalg.det(np.eye(k)[list(perm)])
        self.idx = torch.as_tensor(idx.reshape(-1), device=dev); self.sg = torch.as_tensor(sg.reshape(-1), dtype=C, device=dev)
        self.flat = torch.as_tensor([sum(t[i] * M ** (k - 1 - i) for i in range(k)) for t in Tr], device=dev)
        self.iu = np.triu_indices(nT, 1); self.nv = nT * nT

    def unpack(self, Y):
        return (self.sg[:, None] * Y[self.idx][:, self.idx] * self.sg[None, :]).reshape((self.M,) * (2 * self.k))

    def pack(self, g):
        g = g.reshape(self.M ** self.k, self.M ** self.k); return g[self.flat][:, self.flat]

    def hv(self, Y):
        Y = 0.5 * (Y + Y.conj().T); iu = self.iu
        return np.concatenate([np.real(np.diag(Y)), np.sqrt(2) * Y[iu].real, np.sqrt(2) * Y[iu].imag])

    def hm(self, v):
        nT, iu = self.nT, self.iu; Y = np.zeros((nT, nT), dtype=complex); Y[np.diag_indices(nT)] = v[:nT]
        z = (v[nT:nT + len(iu[0])] + 1j * v[nT + len(iu[0]):]) / np.sqrt(2); Y[iu] = z; Y.T[iu] = z.conj(); return Y


# ----------------------------------------------------------------------------------------------- full closed flow
class ClosedBathFlow:
    def __init__(self, S, A1, kT=KT, graph=True):
        self.S = S; self.M = M = S["M"]; self.N = S["N"]; self.A1 = A1; self.kT = kT
        self.F = r3.Rank3Flow(S["h"], S["V"], self.N); self.B = Rank3Bath(M); self.P = Packer(M)
        self.h, self.V = S["h"], S["V"]
        self.graph = None
        if graph and dev.type == "cuda": self._capture()

    def g1_of(self, g3):
        N = self.N
        return torch.einsum("psvqsv->pq", g3) / ((N - 1) * (N - 2))

    def R_of(self, g3):
        g1 = self.g1_of(g3).cpu().numpy()
        f = self.h + np.einsum("prqs,rs->pq", self.V, g1)
        return torch.as_tensor(R_of_f(f, self.A1, self.kT, self.M), dtype=C, device=dev)

    def _rate_given_R(self, g3, R):
        F = self.F
        g1, g2, tab = F.lower(g3)
        return F.drift_core(g3, hermitian=True) + F.collision_fact(tab, hermitian=True) + self.B.rate(R, g3, tab=tab)

    def _capture(self):
        M = self.M
        self.s_g3 = torch.zeros((M,) * 6, dtype=C, device=dev); self.s_R = torch.zeros((M,) * 4, dtype=C, device=dev)
        st = torch.cuda.Stream(); st.wait_stream(torch.cuda.current_stream())
        with torch.cuda.stream(st):
            for _ in range(2): self._rate_given_R(self.s_g3, self.s_R)
        torch.cuda.current_stream().wait_stream(st)
        self.graph = torch.cuda.CUDAGraph()
        with torch.cuda.graph(self.graph): self.s_out = self._rate_given_R(self.s_g3, self.s_R)

    def rate(self, g3, bath=True):
        R = self.R_of(g3) if bath else torch.zeros((self.M,) * 4, dtype=C, device=dev)
        if self.graph is None: return self._rate_given_R(g3, R)
        self.s_g3.copy_(g3); self.s_R.copy_(R); self.graph.replay(); return self.s_out.clone()

    def rateY(self, Y):
        return self.P.pack(self.rate(self.P.unpack(Y)))


# ----------------------------------------------------------------------------------------------- setup
def setup():
    import commutator_structure as cs
    from molecular_2rdm import molecule
    S = r3.system("H4")
    mol, mf, M, h, V, enuc = molecule(cs.H4[0], "sto-3g", 0, cs.H4[2])
    rng = np.random.default_rng(3); A1 = [cs.dipole(mol, mf, M)]
    for _ in range(3):
        B = rng.normal(size=(M, M)); A1.append((0.5 * (B + B.T) / np.sqrt(M)).astype(complex))
    return S, A1


def fock_dissipator(rho, g1, S, A1, kT=KT):
    from bath_rank2 import davies_onebody, sector_op_general
    M, h, V, dets = S["M"], S["h"], S["V"], S["dets"]
    f = h + np.einsum("prqs,rs->pq", V, g1)
    jumps, R = davies_onebody(f, A1, kT, M)
    Drho = np.zeros_like(rho)
    for g, l, wv in jumps:
        L = sector_op_general(l, M, dets); LdL = L.conj().T @ L
        Drho += g * (L @ rho @ L.conj().T - 0.5 * (LdL @ rho + rho @ LdL))
    return Drho, R


def cone_mins(g1, g2, M):
    import commutator_structure as cs
    from channel_cones import q_matrix, g_matrix
    ev = lambda X: float(np.linalg.eigvalsh(0.5 * (X + X.conj().T)).min())
    return ev(cs.to_mat2(g2, M) / 2), ev(q_matrix(g1, g2, M)), ev(g_matrix(g1, g2, M))


def sticks(S, rho, kick=0.3):
    es, Ue, Mu = S["es"], S["Ue"], S["Mu"]
    Uk = sla.expm(-1j * kick * Mu); rk = Uk @ rho @ Uk.conj().T
    re = Ue.conj().T @ rk @ Ue; me = Ue.conj().T @ Mu @ Ue; out = {}
    for m in range(len(es)):
        for n in range(len(es)):
            om = es[m] - es[n]
            if om < 1e-6: continue
            out[round(om, 5)] = out.get(round(om, 5), 0j) + me[n, m] * re[m, n]
    return sorted(((2 * abs(v), k) for k, v in out.items()), reverse=True)


# ----------------------------------------------------------------------------------------------- validate
def validate():
    S, A1 = setup(); M, N, dets = S["M"], S["N"], S["dets"]
    print("bath eta = %g, kT = %.2f, %d couplings" % (br.ETA, KT, len(A1)))
    A = r3.fock_annihilators(M)
    fp = np.load("results/thermal_fixedpoints_annealed_kT0.50.npz")
    Uk = sla.expm(-1j * 0.3 * S["Mu"])
    B = Rank3Bath(M); F = r3.Rank3Flow(S["h"], S["V"], N)
    print("g4 slots: %s ; g3 terms %d" % ({"abcd"[s]: len(sp["terms"]) for s, sp in B.slots.items()}, len(B.g3terms)))
    for lab, rho in (("annealed exact fixed point rho_0.0005 (mixed)", fp["rho_0.0005"]),
                     ("kicked rho_0.0005 (mixed)", Uk @ fp["rho_0.0005"] @ Uk.conj().T),
                     ("kicked FCI ground state (pure)", r3.states(S)["kicked ground (pure)"])):
        G = r3.rdms_of_rho(rho, dets, M, (1, 2, 3, 4), A)
        g1n = G[1].cpu().numpy()
        Drho, Rn = fock_dissipator(rho, g1n, S, A1)
        d3x = r3.rdms_of_rho(Drho, dets, M, (3,), A)[3]
        f = S["h"] + np.einsum("prqs,rs->pq", S["V"], g1n)
        Rv = R_of_f(f, A1, KT, M); R = torch.as_tensor(Rv, dtype=C, device=dev)
        print("\n--- %s" % lab)
        print("vectorised R vs bath_rank2.davies_onebody R: %.1e (|R| %.3e)" % (np.abs(Rv - Rn).max(), np.linalg.norm(Rn)))
        d_np = dissipator.gamma_dot(3, Rn, {("G", 1): g1n, ("G", 2): G[2].cpu().numpy(), ("G", 3): G[3].cpu().numpy(), ("G", 4): G[4].cpu().numpy()}, M)
        print("numpy Wick rank-3 dissipator (exact g4) vs Fock-space D[rho] -> gamma_3: %.1e  (|d3| %.4e)" % (np.abs(d_np - d3x.cpu().numpy()).max(), nrm(d3x)))
        full = B.rate(R, G[3], g4=G[4], hermitian=False); herm = B.rate(R, G[3], g4=G[4], hermitian=True)
        print("GPU core form, exact g4: all four slots %.1e ; Y4 + Y4^dag (slots c,b) %.1e   (max abs vs Fock)" % (float((full - d3x).abs().max()), float((herm - d3x).abs().max())))
        g1, g2, tab = F.lower(G[3])
        cl = B.rate(R, G[3], tab=tab)
        s4 = F.sep4(tab)
        print("orbit-reduced sep_4 cores (%s terms) vs explicit core of the formed sep_4: %.1e"
              % ({"abcd"[s_]: len(B.slots[s_]["sep"]) for s_ in B.slots_used}, nrm(cl - B.rate(R, G[3], g4=s4)) / nrm(cl)))
        del s4
        print("closure (g4 -> sep_4): |Diss_3 closed - exact| / |exact| = %.3e ; g4 part alone: exact %.4e closed %.4e"
              % (nrm(cl - d3x) / nrm(d3x), nrm(B.rate(R, 0 * G[3], g4=G[4])), nrm(B.rate(R, 0 * G[3], tab=tab))))
        rho_dot = -1j * (S["Hs"] @ rho - rho @ S["Hs"]) + Drho
        tot_x = r3.rdms_of_rho(rho_dot, dets, M, (3,), A)[3]
        tot_c = F.rate_herm(G[3]) + cl
        print("TOTAL closed rate (H + bath) vs exact d/dt gamma_3: |diff| %.4e, |exact| %.4e  (H part alone: |closed - exact| %.4e)"
              % (nrm(tot_c - tot_x), nrm(tot_x), nrm(F.rate_herm(G[3]) - r3.rdms_of_rho(-1j * (S["Hs"] @ rho - rho @ S["Hs"]), dets, M, (3,), A)[3])))
        print("trace of closed bath rate %.1e ; Hermiticity %.1e" % (abs(complex(torch.einsum("pvxpvx->", cl))), nrm(cl - cl.reshape(M ** 3, M ** 3).conj().T.reshape((M,) * 6))))
    # timing
    CF = ClosedBathFlow(S, A1)
    g3 = r3.rdms_of_rho(fp["rho_0.0005"], dets, M, (3,), A)[3]
    r_ng = CF._rate_given_R(g3, CF.R_of(g3)); r_g = CF.rate(g3)
    print("\ngraphed vs ungraphed total rate: %.1e" % (nrm(r_g - r_ng) / nrm(r_ng)))
    for lab, fn in (("R_of (CPU)", lambda: CF.R_of(g3)), ("bath only", lambda: CF.B.rate(CF.R_of(g3), g3, tab=CF.F.lower(g3)[2])),
                    ("total ungraphed", lambda: CF._rate_given_R(g3, CF.R_of(g3))), ("total graphed", lambda: CF.rate(g3)),
                    ("total graphed, packed in/out", lambda: CF.rateY(CF.P.pack(g3)))):
        fn(); torch.cuda.synchronize(); t0 = time.time()
        for _ in range(5): fn()
        torch.cuda.synchronize(); print("  %-30s %.4f s" % (lab, (time.time() - t0) / 5))


# ----------------------------------------------------------------------------------------------- fixed point
def fixed_point(out="results/rank3_bath_fixedpoint_kT0.50_eta5e-4.npz", eta_path=(5e-4,), maxit=8, tol=1e-10):
    S, A1 = setup(); M, N, dets = S["M"], S["N"], S["dets"]
    A = r3.fock_annihilators(M)
    fp = np.load("results/thermal_fixedpoints_annealed_kT0.50.npz"); rho = fp["rho_0.0005"]
    CF = ClosedBathFlow(S, A1); P = CF.P; nT, nv = P.nT, P.nv
    G = r3.rdms_of_rho(rho, dets, M, (1, 2, 3), A)
    T = lambda a: torch.as_tensor(a, dtype=C, device=dev)
    f = lambda v: P.hv(CF.rateY(T(P.hm(v))).cpu().numpy())
    x = P.hv(P.pack(G[3]).cpu().numpy())
    assert nrm(P.unpack(T(P.hm(x))) - G[3]) < 1e-12
    tvec = np.zeros(nv); tvec[:nT] = 1.0; ttarget = N * (N - 1) * (N - 2) / 6.0
    def jac(x, e=1e-5):
        J = np.zeros((nv, nv)); t0 = time.time()
        for i in range(nv):
            d = np.zeros(nv); d[i] = e; J[:, i] = (f(x + d) - f(x - d)) / (2 * e)
        print("      Jacobian %dx%d in %.0fs" % (nv, nv, time.time() - t0), flush=True); return J
    print("start: exact-within-A3 fixed point gamma_3, |closed rate| = %.3e (exact rate there: 0 to |L rho| ~ 1e-15)" % np.linalg.norm(f(x)), flush=True)
    for eta in eta_path:
        br.ETA = eta; J = None
        for it in range(maxit):
            r = f(x); nr = np.linalg.norm(r)
            print("   eta=%.1e Newton %d: |F| = %.3e  tr-err %.1e" % (eta, it, nr, tvec @ x - ttarget), flush=True)
            if nr < tol: break
            if J is None or it % 2 == 0:
                J = jac(x); Jp = np.linalg.pinv(np.vstack([J, tvec[None, :]]), rcond=1e-11)
            x = x - Jp @ np.concatenate([r, [tvec @ x - ttarget]])
        else:
            r = f(x); nr = np.linalg.norm(r)
    J = jac(x)
    np.savez(out, x=x, J=J, eta=br.ETA, residual=nr)
    report_fp(S, CF, x, J, rho, out)
    return x, J


def report_fp(S, CF, x, J, rho, out):
    M, N, dets = S["M"], S["N"], S["dets"]; P = CF.P; nT, nv = P.nT, P.nv
    A = r3.fock_annihilators(M); T = lambda a: torch.as_tensor(a, dtype=C, device=dev)
    G = r3.rdms_of_rho(rho, dets, M, (1, 2, 3), A)
    g3 = P.unpack(T(P.hm(x))); g1, g2, tab = CF.F.lower(g3)
    res = np.linalg.norm(P.hv(CF.rateY(T(P.hm(x))).cpu().numpy()))
    print("\n=== rank-3 closed fixed point (H + Davies-in-f bath, eta=%g, lambda_4 = 0)" % br.ETA)
    print("residual |F| %.2e ; Tr gamma_3 - 24 = %.1e ; |gamma_2 - exact|/|exact| %.4f ; |gamma_3 - exact|/|exact| %.4f ; |gamma_1 - exact|/|exact| %.4f"
          % (res, float(torch.einsum("pvxpvx->", g3).real) - 24, nrm(g2 - G[2]) / nrm(G[2]), nrm(g3 - G[3]) / nrm(G[3]), nrm(g1 - G[1]) / nrm(G[1])))
    E = lambda a, b: float(np.real(np.einsum("pq,pq", S["h"], a) + 0.25 * np.einsum("pvqw,pvqw", S["V"], b)))
    print("energy: closure %.6f  exact-within-A3 %.6f" % (E(g1.cpu().numpy(), g2.cpu().numpy()), E(G[1].cpu().numpy(), G[2].cpu().numpy())))
    mc = cone_mins(g1.cpu().numpy(), g2.cpu().numpy(), M); mx = cone_mins(G[1].cpu().numpy(), G[2].cpu().numpy(), M)
    d3c = float(np.linalg.eigvalsh(P.pack(g3).cpu().numpy()).min()); d3x = float(np.linalg.eigvalsh(P.pack(G[3]).cpu().numpy()).min())
    print("min eig  D %+.3e (exact %+.3e)  Q %+.3e (%+.3e)  G %+.3e (%+.3e)  D3 (triple matrix) %+.3e (%+.3e)" % (mc[0], mx[0], mc[1], mx[1], mc[2], mx[2], d3c, d3x))
    lam, Rv = np.linalg.eig(J); Li = np.linalg.inv(Rv)
    nz = np.argsort(np.abs(lam))[:3]
    print("Jacobian: max Re(lambda) %.3e ; modes with Re > 1e-7: %d ; Re > 0 excluding the trace null mode: %d ; three smallest |lambda| %s ; cond(R) %.1e"
          % (lam.real.max(), (lam.real > 1e-7).sum(), (lam.real > 1e-9).sum() - 1, ["%.1e%+.1ei" % (l.real, l.imag) for l in lam[nz]], np.linalg.cond(Rv)))
    grow = np.where(lam.real > 1e-7)[0]
    # dipole readout and linearised kick
    mu1 = S["mu1"]; t = lambda v: P.unpack(T(P.hm(v)))
    E_ = np.eye(nv)
    mvec = np.array([float(torch.einsum("pq,psvqsv->", T(mu1), t(E_[i])).real) / ((N - 1) * (N - 2)) for i in range(nv)])
    eps = 1e-4; ue = T(sla.expm(-1j * eps * mu1))
    gk = torch.einsum("pa,vb,xc,abcdef,qd,we,yf->pvxqwy", ue.conj(), ue.conj(), ue.conj(), g3, ue, ue, ue)
    dx0 = (P.hv(P.pack(gk).cpu().numpy()) - x) / eps
    st = (mvec @ Rv) * (Li @ dx0)
    for i in grow:
        print("   growing mode: lambda = %+.3e %+.4fi, dipole amplitude (kick 0.3) %.2e" % (lam[i].real, lam[i].imag, 0.6 * abs(st[i])))
    o = [i for i in np.argsort(-np.abs(st)) if lam[i].imag > 1e-6][:16]
    ex = sticks(S, rho)
    print("CLOSURE lines  w(amplitude at kick 0.3; damping -Re):  " + "  ".join("%.4f(%.4f; %.1e)" % (lam[i].imag, 0.6 * abs(st[i]), -lam[i].real) for i in o))
    print("EXACT sticks   w(amplitude):                         " + "  ".join("%.4f(%.4f)" % (o_, a_) for a_, o_ in ex[:16]))
    print("\n  exact w (amp) | nearest closure line with amp > 0.004: w (amp, damping), error")
    for a_, o_ in ex[:10]:
        m = (lam.imag > 1e-6) & (0.6 * np.abs(st) > 0.004)
        i = np.where(m)[0][np.argmin(np.abs(lam.imag[m] - o_))]
        print("  %.4f (%.4f) | %.4f (%.4f, %.1e)  %+.4f" % (o_, a_, lam[i].imag, 0.6 * abs(st[i]), -lam[i].real, lam[i].imag - o_))
    z = dict(np.load(out)); z.update(lam=lam, stren=st, ex_om=np.array([o_ for _, o_ in ex]), ex_amp=np.array([a_ for a_, _ in ex]))
    np.savez(out, **z)


# ----------------------------------------------------------------------------------------------- kicked run
def run(T_end, dt, fpfile="results/rank3_bath_fixedpoint_kT0.50_eta5e-4.npz", tag="results/rank3_kicked_kT0.50_eta5e-4"):
    S, A1 = setup(); M, N, dets = S["M"], S["N"], S["dets"]
    z = np.load(fpfile); x = z["x"]; br.ETA = float(z["eta"])
    CF = ClosedBathFlow(S, A1); P = CF.P; T = lambda a: torch.as_tensor(a, dtype=C, device=dev)
    A = r3.fock_annihilators(M)
    Y = T(P.hm(x)); g3 = P.unpack(Y)
    print("fixed point loaded (%s): residual %.2e, eta %g" % (fpfile, np.linalg.norm(P.hv(CF.rateY(Y).cpu().numpy())), br.ETA), flush=True)
    # kick: exact one-body rotation of gamma_3; check against the RDM of the kicked density operator at the exact state
    u = T(sla.expm(-1j * 0.3 * S["mu1"]))
    rotk = lambda g: torch.einsum("pa,vb,xc,abcdef,qd,we,yf->pvxqwy", u.conj(), u.conj(), u.conj(), g, u, u, u)
    rho = np.load("results/thermal_fixedpoints_annealed_kT0.50.npz")["rho_0.0005"]; Uk = sla.expm(-1j * 0.3 * S["Mu"])
    gx = r3.rdms_of_rho(rho, dets, M, (3,), A)[3]; gxk = r3.rdms_of_rho(Uk @ rho @ Uk.conj().T, dets, M, (3,), A)[3]
    print("kick check on the exact state: |rotated gamma_3 - gamma_3(U rho U^dag)| = %.1e (|gamma_3| %.3f)" % (nrm(rotk(gx) - gxk), nrm(gxk)), flush=True)
    del gx, gxk
    Y = P.pack(rotk(g3)); Y = 0.5 * (Y + Y.conj().T)
    mu1 = T(S["mu1"]); nrec = int(round(0.5 / dt)); ns = int(round(T_end / dt))
    rec = {k: [] for k in ("t", "mu", "trace", "minD", "minQ", "minG", "minD3")}
    def record(k, Y):
        g3 = P.unpack(Y); g1 = CF.g1_of(g3); g2 = torch.einsum("pvsqws->pvqw", g3) / (N - 2)
        rec["t"].append(k * dt); rec["mu"].append(float(torch.einsum("pq,pq->", mu1, g1).real)); rec["trace"].append(float(torch.trace(Y).real) * 6 - 24)
        mD, mQ, mG = cone_mins(g1.cpu().numpy(), g2.cpu().numpy(), M)
        rec["minD"].append(mD); rec["minQ"].append(mQ); rec["minG"].append(mG)
        rec["minD3"].append(float(np.linalg.eigvalsh(Y.cpu().numpy()).min()))
    def save(final=False):
        np.savez(tag + ".npz", **{k: np.array(v) for k, v in rec.items()}, dt=dt, T_end=T_end, eta=br.ETA, Y_last=Y.cpu().numpy(), done=final)
    t0 = time.time(); first_out = {}
    for k in range(ns + 1):
        if k % nrec == 0:
            record(k, Y)
            for c in ("minD", "minQ", "minG", "minD3"):
                if rec[c][-1] < 0 and c not in first_out:
                    first_out[c] = k * dt; print("  cone %s first negative at t = %.1f: %.2e" % (c, k * dt, rec[c][-1]), flush=True)
            if not np.isfinite(rec["mu"][-1]) or abs(rec["trace"][-1]) > 1:
                print("DIVERGED at t = %.1f" % (k * dt), flush=True); save(); return
            if k % (100 * nrec) == 0:
                save(); el = time.time() - t0
                print("  t=%7.1f mu %+.5f tr %+.1e min D/Q/G %+.2e %+.2e %+.2e D3 %+.2e  (%.0fs, %.3f s/step, ETA %.1f h)"
                      % (k * dt, rec["mu"][-1], rec["trace"][-1], rec["minD"][-1], rec["minQ"][-1], rec["minG"][-1], rec["minD3"][-1], el, el / max(k, 1), el / max(k, 1) * (ns - k) / 3600), flush=True)
        if k < ns:
            k1 = CF.rateY(Y); k2 = CF.rateY(Y + 0.5 * dt * k1); k3 = CF.rateY(Y + 0.5 * dt * k2); k4 = CF.rateY(Y + dt * k3)
            Y = Y + (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4); Y = 0.5 * (Y + Y.conj().T)
    save(final=True)
    print("done in %.0f s; most negative over run: D %.2e Q %.2e G %.2e D3 %.2e" % (time.time() - t0, *[min(rec[c]) for c in ("minD", "minQ", "minG", "minD3")]), flush=True)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "validate"
    if mode == "validate": validate()
    elif mode == "fixedpoint": fixed_point()
    elif mode == "run": run(float(sys.argv[2]), float(sys.argv[3]))
