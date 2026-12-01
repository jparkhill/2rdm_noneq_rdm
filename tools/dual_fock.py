"""Propagating the generator K (rho = exp(-K)/Z) instead of the densities.  Mechanism tests on H4/STO-3G, Fock space 2^8, grand canonical.
State variable: K in V_2 = span{1, a+_p a_q, a+_p a+_t a_u a_q} (849 real coordinates c, K = sum_I c_I B_I, B_I Hermitian, Hilbert-Schmidt orthonormal).
Equation of motion: dK/dt = P_m( -i [H, K] ),  P_m = projection onto V_2 orthogonal in the metric m:
   KM  : Kubo-Mori metric of rho(K) itself                  (exact maximum-entropy closure; reference, exponential cost)
   G   : Kubo-Mori metric of the Gaussian reference rho_G = exp(-f)/Z_G, f = thermal Hartree-Fock one-body operator of K (self-consistent
         f_pq = k1_pq + sum_tu x_ptqu n_tu, n = 1/(exp(f)+1));  = "drop the three-body part normal-ordered relative to the reference"
   Ga  : as G, with (B_I, L B_J)_G replaced by its antisymmetric part (real poles by construction; the thermal state is then not exactly fixed)
   HS  : Hilbert-Schmidt metric (state independent, flow linear in K)
Readouts: exact (rho = exp(-K)/Z, positivity automatic) and first-order perturbative (gamma_1 = n(f), lambda_2 = -w(eps) x' in the eigenbasis of f).
mode 'lr': linear response at the thermal state K0 = beta (H - mu N): poles = eigenvalues of A_m = g_m^-1 (B, -i[H,B])_m, dipole sticks, vs exact.
mode 'prop': nonlinear propagation after the kick exp(-i kick mu_x).
usage: tools/dual_fock.py lr [beta] [g]   |   tools/dual_fock.py prop [beta] [g] [kick] [T] [dt]"""
import sys, itertools, time, numpy as np, torch, scipy.linalg as sla
from scipy.optimize import brentq
sys.path.insert(0, "."); sys.path.insert(0, "tools")
import rank3_flow as r3
MODE = sys.argv[1]; beta = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0; g_ = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
import os; dev = os.environ.get("QDEV", "cuda"); Cx = torch.complex128; R64 = torch.float64; tn = lambda a: torch.as_tensor(np.asarray(a), dtype=Cx, device=dev)
S = r3.system("H4"); M = S["M"]; h = np.real(S["h"]); V = np.real(S["V"]); mu1 = np.real(np.asarray(S["mu1"])); Nbar = 4.0
A = r3.fock_annihilators(M, device="cpu").numpy().real; Ad = A.transpose(0, 2, 1); dim = 1 << M
Nop = sum(Ad[p] @ A[p] for p in range(M)); P2 = np.array([A[u] @ A[q] for q in range(M) for u in range(M)]); P2d = P2.transpose(0, 2, 1)
H1 = np.einsum("pq,pab,qbc->ac", h, Ad, A, optimize=True); HV = 0.25 * np.einsum("ij,iab,jbc->ac", V.reshape(M * M, M * M), P2d, P2, optimize=True)
Hf = H1 + g_ * HV; Muf = np.einsum("pq,pab,qbc->ac", mu1, Ad, A, optimize=True); nel = np.rint(np.diag(Nop)).astype(int)
secs = [np.where(nel == N)[0] for N in range(M + 1)]; blk = lambda X: [tn(X[np.ix_(s, s)]) for s in secs]
ai = np.concatenate([np.repeat(s, len(s)) for s in secs]); bi = np.concatenate([np.tile(s, len(s)) for s in secs]); pos = {(a, b): i for i, (a, b) in enumerate(zip(ai, bi))}
tperm = np.array([pos[(b, a)] for a, b in zip(ai, bi)]); off = np.cumsum([0] + [len(s) ** 2 for s in secs])
ops = [np.eye(dim)[ai, bi][None]] + [np.array([(Ad[p] @ A[q])[ai, bi] for q in range(M)]) for p in range(M)] + [np.einsum("ab,jbc->jac", P2d[i], P2)[:, ai, bi] for i in range(M * M)]
Z = torch.as_tensor(np.concatenate(ops), dtype=R64, device=dev); out = []
for Y, ph in ((0.5 * (Z + Z[:, tperm]), 1.0), (0.5 * (Z - Z[:, tperm]), 1j)):
    w, u = torch.linalg.eigh(Y @ Y.T); k = w > 1e-10 * w.max(); out.append(ph * ((u[:, k] / w[k].sqrt()).T @ Y).to(Cx))
Bm = torch.cat(out).T.contiguous(); r = Bm.shape[1]; Bs = [Bm[off[N]:off[N + 1]].reshape(len(s), len(s), r) for N, s in enumerate(secs)]
coords = lambda Xb: sum(torch.real(torch.einsum("abI,ab->I", B.conj(), X)) for B, X in zip(Bs, Xb)); from_c = lambda c: [B @ c.to(Cx) for B in Bs]
Hb, Nb, Mub = blk(Hf), blk(Nop), blk(Muf); hv, muv = coords(Hb), coords(Mub)
print("dim V_2 = %d; H in V_2 to %.1e" % (r, float(sum(torch.linalg.norm(a - b) for a, b in zip(from_c(hv), Hb)))))
comm = lambda Xb, Yb: [-1j * (x @ y - y @ x) for x, y in zip(Xb, Yb)]                        # -i [X, Y]
def weights(Kb):
    eg = [torch.linalg.eigh(k) for k in Kb]; kmin = min(float(e[0].min()) for e in eg); Zp = sum(float(torch.exp(-(e[0] - kmin)).sum()) for e in eg); W = []; P = []
    for k, U in eg:
        p = torch.exp(-(k - kmin)) / Zp; dk = k[:, None] - k[None, :]; sm = dk.abs() < 1e-9; W.append(torch.where(sm, p[:, None].expand_as(dk), (p[None, :] - p[:, None]) / torch.where(sm, torch.ones_like(dk), dk))); P.append(p)
    return eg, W, P
rot = lambda eg, Xb: [U.conj().T @ X @ U for (k, U), X in zip(eg, Xb)]
def gram(eg, W):
    Br = [torch.einsum("ca,cdI,db->abI", U.conj(), B, U) for (k, U), B in zip(eg, Bs)]; g = sum(torch.real(torch.einsum("abI,ab,abJ->IJ", b.conj(), w.to(Cx), b)) for b, w in zip(Br, W)); return Br, 0.5 * (g + g.T)
inner = lambda Br, W, Xr: sum(torch.real(torch.einsum("abI,ab,ab->I", b.conj(), w.to(Cx), x)) for b, w, x in zip(Br, W, Xr))
expect = lambda eg, P, Ob: sum(float(torch.real(torch.einsum("ab,b,ab->", (U.conj().T @ O @ U).diagonal()[None] * 0 + 1, p.to(Cx), torch.diag(U.conj().T @ O @ U)[None])) / 1) for (k, U), p, O in zip(eg, P, Ob)) if False else sum(float(torch.real((torch.diag(U.conj().T @ O @ U) * p).sum())) for (k, U), p, O in zip(eg, P, Ob))
rho_b = lambda eg, P: [(U * p.to(Cx)) @ U.conj().T for (k, U), p in zip(eg, P)]
# vacuum-ordered coefficients of K and the thermal Hartree-Fock reference of K
e0 = np.zeros(dim); e0[0] = 1.0; v1 = np.array([Ad[p] @ e0 for p in range(M)]); v2 = np.array([Ad[q] @ Ad[u] @ e0 for q in range(M) for u in range(M)]); At = tn(A); Adt = tn(Ad); I8 = np.eye(M)
def full(Kb):
    K = np.zeros((dim, dim), dtype=complex)
    for s, k in zip(secs, Kb): K[np.ix_(s, s)] = k.cpu().numpy()
    return K
def vac_coeffs(Kb):
    K = full(Kb); k0 = K[0, 0].real; k1 = v1 @ K @ v1.T - k0 * I8; K2 = (v2 @ K @ v2.T).reshape(M, M, M, M)          # K2[p,t,q,u] = <pt|K|qu>
    x = K2 - k0 * (np.einsum("pq,tu->ptqu", I8, I8) - np.einsum("pu,tq->ptqu", I8, I8)) - (np.einsum("pq,tu->ptqu", k1, I8) - np.einsum("pu,tq->ptqu", k1, I8) + np.einsum("pq,tu->ptqu", I8, k1) - np.einsum("pu,tq->ptqu", I8, k1))
    return k0, k1, x
def hf_ref(Kb, n0=None):
    k0, k1, x = vac_coeffs(Kb); n = np.eye(M) * 0.5 if n0 is None else n0
    for it in range(500):
        f = k1 + np.einsum("ptqu,tu->pq", x, n); f = 0.5 * (f + f.conj().T); e, U = np.linalg.eigh(f); nn = ((U / (np.exp(e) + 1)) @ U.conj().T).T; d = np.abs(nn - n).max()                # n[t,u] = <a+_t a_u> = [1/(exp(f)+1)]_ut (transpose was missing before 2026-12-01: wrong reference for complex K); n = 0.5 * n + 0.5 * nn
        if d < 1e-13: break
    return f, n, x, e, U
def ref_blocks(f): return blk(np.einsum("pq,pab,qbc->ac", f, Ad, A, optimize=True))
def readout1(Kb, n0=None):                               # first-order perturbative readout: gamma_1 = n(f), lambda_2 = -w x' (eigenbasis of f)
    f, n, x, e, U = hf_ref(Kb, n0); xp = np.einsum("pk,tl,ptqu,qm,un->klmn", U.conj(), U.conj(), x, U, U, optimize=True); nk = 1 / (np.exp(e) + 1); ln, lb = -np.logaddexp(0, e), -np.logaddexp(0, -e)
    lnA = ln[:, None, None, None] + ln[None, :, None, None] + lb[None, None, :, None] + lb[None, None, None, :]; lnB = lb[:, None, None, None] + lb[None, :, None, None] + ln[None, None, :, None] + ln[None, None, None, :]
    d = np.abs(lnB - lnA); w = np.exp(np.maximum(lnA, lnB)) * np.where(d < 1e-6, 1 - d / 2, -np.expm1(-d) / np.where(d < 1e-6, 1, d)); lam = np.einsum("pk,tl,klmn,qm,un->ptqu", U, U, -w * xp, U.conj(), U.conj(), optimize=True)
    g1 = n; return g1, np.einsum("pq,tu->ptqu", g1, g1) - np.einsum("pu,tq->ptqu", g1, g1) + lam, n
pi_ = np.array(list(itertools.combinations(range(M), 2)))
def cones(g1, g2):
    D = g2[pi_[:, 0], pi_[:, 1]][:, pi_[:, 0], pi_[:, 1]]
    Q = (np.einsum("qs,pr->pqrs", I8, I8) - np.einsum("ps,qr->pqrs", I8, I8) - np.einsum("qs,rp->pqrs", I8, g1) + np.einsum("ps,rq->pqrs", I8, g1) + np.einsum("qr,sp->pqrs", I8, g1) - np.einsum("pr,sq->pqrs", I8, g1) + np.einsum("srqp->pqrs", g2))
    Q = Q[pi_[:, 0], pi_[:, 1]][:, pi_[:, 0], pi_[:, 1]]; G = (np.einsum("qs,pr->pqrs", I8, g1) - np.einsum("psrq->pqrs", g2)).reshape(M * M, M * M)
    return [np.linalg.eigvalsh(0.5 * (X + X.conj().T)).min() for X in (D, Q, G)]
def rdms(rb):
    rho = full(rb); g1 = np.einsum("pab,qbc,ca->pq", Ad, A, rho, optimize=True); return g1, np.einsum("iab,jbc,ca->ij", P2d, P2, rho, optimize=True).reshape(M, M, M, M)
def exact_state(mu):
    w, U = np.linalg.eigh(Hf - mu * Nop); p = np.exp(-beta * (w - w[0])); p /= p.sum(); return (U * p) @ U.T
mu = brentq(lambda m: np.trace(exact_state(m) @ Nop) - Nbar, -6, 6, xtol=1e-13); K0 = [beta * (a - mu * b) for a, b in zip(Hb, Nb)]; c0 = coords(K0)
eg0, W0, P0 = weights(K0); print("beta %g, g %g: mu = %.5f; <N> = %.6f; E = %.6f" % (beta, g_, mu, expect(eg0, P0, Nb), expect(eg0, P0, Hb)), flush=True)
def pinv_solve(g, R, rc=1e-11):
    w, u = torch.linalg.eigh(g); k = w > rc * w.max(); return (u[:, k] / w[k]) @ (u[:, k].T @ R), int(k.sum())
def generator(which, Kb, n0=None):                       # returns the projection data (Br, W, g) for metric 'which' at state K
    if which == "HS": return None
    ref = Kb if which == "KM" else ref_blocks(hf_ref(Kb, n0)[0]); eg, W, P = weights(ref); Br, g = gram(eg, W); return eg, W, Br, g
if MODE == "lr":
    Tb = [-1j * (torch.einsum("ab,bcI->acI", H_, B) - torch.einsum("abI,bc->acI", B, H_)) for H_, B in zip(Hb, Bs)]                 # -i [H, B_I]
    Br0, g0 = gram(eg0, W0); mv = -(inner(Br0, W0, rot(eg0, Mub)) - expect(eg0, P0, Mub) * torch.stack([torch.tensor(0.0, dtype=R64, device=dev)] * r)); vB = sum(torch.real(torch.einsum("abI,ab->I", b.conj(), torch.diag(p).to(Cx))) for b, p in zip(Br0, P0))
    mv = -(inner(Br0, W0, rot(eg0, Mub)) - expect(eg0, P0, Mub) * vB); ck = coords(comm(Mub, K0))                                     # readout vector; dK(0) per unit kick = -i[mu, K0]
    Es = [np.linalg.eigh(H_.cpu().numpy()) for H_ in Hb]; kk = [beta * (e - mu * N) for N, (e, U) in enumerate(Es)]; kmin = min(k.min() for k in kk); Zp = sum(np.exp(-(k - kmin)).sum() for k in kk); st = []
    for (e, U), k, m_ in zip(Es, kk, Mub):
        p = np.exp(-(k - kmin)) / Zp; mm = U.conj().T @ m_.cpu().numpy() @ U; om = e[:, None] - e[None, :]; amp = 2 * np.abs(mm) ** 2 * (p[None, :] - p[:, None]); sel = om > 1e-6; st += list(zip(om[sel], amp[sel]))
    st = np.array(st); grid = np.linspace(0.05, 1.5, 2901); spec = lambda om, am: (am[None, :] * np.exp(-0.5 * ((grid[:, None] - om[None, :]) / 0.01) ** 2)).sum(1); sx = spec(st[:, 0], st[:, 1])
    def top(om, am, k=6):
        o = np.round(om, 3); u = np.unique(o); a = np.array([am[o == x].sum() for x in u]); i = np.argsort(-np.abs(a))[:k]; return " ".join("%.3f(%.3f)" % (u[j], a[j]) for j in i)
    print("exact sticks (frequency Ha (amplitude per unit kick)): ", top(st[:, 0], st[:, 1]))
    slope_x = sum(float(torch.real(torch.einsum("ab,ba->", m_, -1j * (H_ @ d_ - d_ @ H_)))) for m_, H_, d_ in zip(Mub, Hb, [-1j * (m_ @ r_ - r_ @ m_) for m_, r_ in zip(Mub, rho_b(eg0, P0))]))
    for which in ("KM", "G", "Ga", "HS"):
        if which == "HS": Am = torch.stack([coords([t[:, :, J] for t in Tb]) for J in range(r)], 1); kept = r
        else:
            eg, W, Br, g = generator("G" if which == "Ga" else which, K0); Tr = [torch.einsum("ca,cdI,db->abI", U.conj(), t, U) for (k, U), t in zip(eg, Tb)]
            R = sum(torch.real(torch.einsum("abI,ab,abJ->IJ", b.conj(), w.to(Cx), t)) for b, w, t in zip(Br, W, Tr)); R = 0.5 * (R - R.T) if which == "Ga" else R; Am, kept = pinv_solve(g, R)
            if which != "KM": print("     %s: static drift at the thermal state |A c0| = %.2e (|c0| %.2e); non-antisymmetry of (B, L B)_m: %.2e" % (which, float(torch.linalg.norm(Am @ c0)), float(torch.linalg.norm(c0)), float(torch.linalg.norm(R + R.T) / torch.linalg.norm(R))))
        ev, Vr = torch.linalg.eig(Am); a = (mv.to(Cx) @ Vr) * torch.linalg.solve(Vr, ck.to(Cx)); ev = ev.cpu().numpy(); a = a.cpu().numpy(); sel = ev.imag > 1e-6
        vis = np.abs(a) > 1e-6 * np.abs(a).max(); sm = spec(ev.imag[sel], 2 * np.abs(a[sel]))
        print("%-3s: metric rank %d/%d; poles: max |Re| %.2e (all), %.2e (dipole-visible); spectrum cosine vs exact %.4f; initial slope %.6f (exact %.6f); |A + A^T|/|A| %.1e" % (
            which, kept, r, np.abs(ev.real).max(), np.abs(ev.real[vis]).max(), sm @ sx / np.linalg.norm(sm) / np.linalg.norm(sx), float(mv @ (Am @ ck)), slope_x, float(torch.linalg.norm(Am + Am.T) / torch.linalg.norm(Am))))
        print("     sticks: ", top(ev.imag[sel], 2 * np.abs(a[sel])), flush=True)
    g1x, g2x = rdms(rho_b(eg0, P0)); g1p, g2p, _ = readout1(K0); Ex = expect(eg0, P0, Hb); E1 = float(np.real((h * g1p).sum() + 0.25 * g_ * (V * g2p).sum()))
    print("first-order readout at the thermal state: |dgamma_1| %.4f  |dgamma_2|/|lambda_2| %.3f  E error %+.5f  dipole error %+.5f  min eig D/Q/G %s (exact %s)" % (
        np.linalg.norm(g1p - g1x), np.linalg.norm(g2p - g2x) / np.linalg.norm(g2x - (np.einsum("pq,tu->ptqu", g1x, g1x) - np.einsum("pu,tq->ptqu", g1x, g1x))), E1 - Ex, float(np.real((mu1 * g1p).sum() - (mu1 * g1x).sum())), np.round(cones(g1p, g2p), 5), np.round(cones(g1x, g2x), 5)))
if MODE == "prop":
    KICK = float(sys.argv[4]) if len(sys.argv) > 4 else 0.3; TT = float(sys.argv[5]) if len(sys.argv) > 5 else 200.0; dt = float(sys.argv[6]) if len(sys.argv) > 6 else 0.05; WHICH = sys.argv[7] if len(sys.argv) > 7 else "G"
    Ukb = [tn(sla.expm(-1j * KICK * m_.cpu().numpy())) for m_ in Mub]; c = coords([u @ k @ u.conj().T for u, k in zip(Ukb, K0)]); nref = [None]
    def rate(c):
        Kb = from_c(c); Tb_ = comm(Hb, Kb)
        if WHICH == "HS": return coords(Tb_)
        if WHICH == "KM": ref = Kb
        else: f, n, *_ = hf_ref(Kb, nref[0]); nref[0] = n; ref = ref_blocks(f)
        eg, W, P = weights(ref); Br, g = gram(eg, W); return torch.linalg.solve(g, inner(Br, W, rot(eg, Tb_))[:, None])[:, 0]
    def observe(c):
        Kb = from_c(c); eg, W, P = weights(Kb); rb = rho_b(eg, P); g1, g2 = rdms(rb); Sv = -sum(float((p * torch.log(p.clamp_min(1e-300))).sum()) for p in P)
        g1p, g2p, _ = readout1(Kb, nref[0]); return [float(np.real((mu1 * g1).sum())), float(np.real((h * g1).sum() + 0.25 * g_ * (V * g2).sum())), Sv, float(np.real(np.trace(g1))), *cones(g1, g2), float(np.real((mu1 * g1p).sum())), *cones(g1p, g2p)]
    Es = [np.linalg.eigh(H_.cpu().numpy()) for H_ in Hb]; r0 = [u @ r_ @ u.conj().T for u, r_ in zip(Ukb, rho_b(eg0, P0))]
    def exact_at(t):
        rb = [tn((U * np.exp(-1j * e * t)) @ U.conj().T) for e, U in Es]; rb = [u @ r_ @ u.conj().T for u, r_ in zip(rb, r0)]; g1, g2 = rdms(rb); return [float(np.real((mu1 * g1).sum())), *cones(g1, g2)]
    nst = int(round(TT / dt)); every = max(1, int(round(0.5 / dt))); t0 = time.time(); obs = [observe(c)]; ex = [exact_at(0.0)]; ts = [0.0]
    print("prop %s: beta %g g %g kick %g T %g dt %g; t = 0: dipole %.5f (exact %.5f) E %.6f S %.5f" % (WHICH, beta, g_, KICK, TT, dt, obs[0][0], ex[0][0], obs[0][1], obs[0][2]), flush=True)
    for i in range(1, nst + 1):
        k1 = rate(c); k2 = rate(c + 0.5 * dt * k1); k3 = rate(c + 0.5 * dt * k2); k4 = rate(c + dt * k3); c = c + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if not torch.isfinite(c).all() or float(c.norm()) > 1e6: print("DIVERGED at t = %.2f" % (i * dt)); break
        if i % every == 0: ts.append(i * dt); obs.append(observe(c)); ex.append(exact_at(i * dt))
        if i % (50 * every) == 0:
            o = np.array(obs); e_ = np.array(ex); print("  t = %5.0f: max|E-E0| %.1e  max|S-S0| %.1e  |K|/|K0| %.4f  dipole rms err (exact readout) %.4f, (1st-order readout) %.4f  [exact signal rms %.4f]  min eig D/Q/G exact-readout %.1e %.1e %.1e | 1st-order %.1e %.1e %.1e | exact dyn %.1e %.1e %.1e  (%.0fs)" % (
                i * dt, np.abs(o[:, 1] - o[0, 1]).max(), np.abs(o[:, 2] - o[0, 2]).max(), float(c.norm() / c0.norm()), np.sqrt(np.mean((o[:, 0] - e_[:, 0]) ** 2)), np.sqrt(np.mean((o[:, 7] - o[:, 7].mean() - e_[:, 0] + e_[:, 0].mean()) ** 2)), np.std(e_[:, 0]),
                *o[:, 4:7].min(0), *o[:, 8:11].min(0), *e_[:, 1:4].min(0), time.time() - t0), flush=True)
    np.savez("results/dual_fock_prop_%s_b%g_g%g_k%g.npz" % (WHICH, beta, g_, KICK), t=np.array(ts), obs=np.array(obs), exact=np.array(ex))
