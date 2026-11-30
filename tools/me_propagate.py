#!/usr/bin/env python3
"""Maximum-entropy (ME) closure, propagated exactly on H4 (STO-3G, M = 8, N = 4, 70-dimensional sector). No bath.

Equation propagated:  dK/dt = P_k(-i[H,K]),  rho = exp(-K)/Z,  K Hermitian in V_k = span of <= k-body operators on the
N-electron sector, P_k the projector onto V_k orthogonal in the Kubo-Mori metric at the current rho,
(A;B) = sum_ab w_ab conj(A_ab) B_ab in the eigenbasis of K, w_ab = (p_b - p_a)/(k_a - k_b).  By docs/XR-EXPFAMILY.md
this is the rank-k RDM EOM closed with lambda_{k+1} of the maximum-entropy state. Nothing else is approximated:
the map K -> rho is done by exact diagonalisation (exponential cost; this is a benchmark of the closure, not a method).
Ranks: k = 2 and k = 3 (adjacent), against exact (k = 4 = full space at N = 4).
Start: K(0) = beta Uk H Uk^dag, Uk = exp(-i 0.3 mu_x) (the kicked FCI Gibbs state, kT = 0.5, exactly in V_2).
 (1) linear response at the Gibbs state: poles (eigenvalues of P ad_H P, anti-Hermitian in the KM metric) and
     dipole sticks, moments M_1, M_3, M_5, for k = 2, 3 and the full space (must reproduce FCI).
 (2) propagation: dipole vs exact, D/Q/G minimum eigenvalues vs exact clearance, energy, entropy; spectra.
usage: tools/me_propagate.py [T2=200] [T3=100]"""
import sys, itertools, time
import numpy as np, scipy.linalg as sla, torch
sys.path.insert(0, "."); sys.path.insert(0, "tools")
import rank3_flow as r3
T2 = float(sys.argv[1]) if len(sys.argv) > 1 else 200.0; T3 = float(sys.argv[2]) if len(sys.argv) > 2 else 100.0
dev = "cuda"; C = torch.complex128
S = r3.system("H4"); M, N, dets, Hs, es, Ue, Mu = (S[k] for k in ("M", "N", "dets", "Hs", "es", "Ue", "Mu"))
A = r3.fock_annihilators(M, device="cpu").numpy().real; n = len(dets); beta = 2.0
def gram_sector(L):                                   # sector matrices of O_I^dag O_J, shape (len, len, n, n)
    Z = np.array([o[:, dets] for o in L]); Zd = np.array([o.T[dets, :] for o in L])
    return np.einsum("ifa,jag->ijfg", Zd, Z, optimize=True)
pairs = list(itertools.combinations(range(M), 2)); triples = list(itertools.combinations(range(M), 3))
Ap = [A[v] @ A[p] for p, v in pairs]; At = [A[w] @ A[v] @ A[p] for p, v, w in triples]
cone_ops = {"D": gram_sector(Ap), "Q": gram_sector([a.T for a in Ap]), "G": gram_sector([A[q].T @ A[p] for p in range(M) for q in range(M)])}
def onb(G4):
    X = torch.as_tensor(G4.reshape(-1, n * n).T, dtype=torch.float64, device=dev)          # (n^2, n_ops), real operators
    w, v = torch.linalg.eigh(X.T @ X); keep = w > 1e-12 * w.max()
    return ((X @ v[:, keep]) / w[keep].sqrt()).cpu().numpy().astype(complex)                # (n^2, r) Hilbert-Schmidt-orthonormal basis
bases = {2: onb(cone_ops["D"]), 3: onb(gram_sector(At)), 4: np.eye(n * n, dtype=complex)}
print("operator spaces on the N = %d sector: dim V_2 = %d, V_3 = %d, full = %d" % (N, bases[2].shape[1], bases[3].shape[1], n * n), flush=True)

# ---------------------------------------------------------------- (1) linear response at the Gibbs state
p0 = np.exp(-beta * (es - es[0])); p0 /= p0.sum(); k0 = beta * es
dk = k0[:, None] - k0[None, :]; sm = np.abs(dk) < 1e-10
W0 = np.where(sm, p0[:, None], (p0[None, :] - p0[:, None]) / np.where(sm, 1, dk)).reshape(-1)
De = (es[:, None] - es[None, :]).reshape(-1); mu_e = (Ue.conj().T @ Mu @ Ue)
dK0 = (-1j * mu_e * (k0[None, :] - k0[:, None])).reshape(-1)          # d/dkappa of Uk K0 Uk^dag at kappa = 0: -i[mu, K0]
tr = np.kron(Ue.conj(), Ue).T if False else None
def to_e(B):                                          # columns: operators in the site basis -> energy eigenbasis
    return np.einsum("ap,pqi,qb->abi", Ue.conj().T, B.reshape(n, n, -1), Ue).reshape(n * n, -1)
print("\n=== (1) linear response at the FCI Gibbs state (kT = 0.5): sticks  frequency (strength), strength = 2|amplitude|")
ex = {}
for a in range(n):
    for b in range(a + 1, n):
        w_ = es[b] - es[a]
        if w_ > 1e-6: ex[round(w_, 3)] = ex.get(round(w_, 3), 0) + 2 * (p0[a] - p0[b]) * abs(mu_e[a, b]) ** 2
def moments(st): return [sum(s * w ** m for w, s in st.items()) for m in (1, 3, 5)]
def show(lab, st, extra=""):
    top = sorted(st.items(), key=lambda kv: -kv[1])[:8]; m = moments(st)
    print("  %-22s %s | M1 %.5f M3 %.5f M5 %.5f %s" % (lab, "  ".join("%.3f (%.4f)" % kv for kv in top), *m, extra), flush=True)
show("exact (direct formula)", ex); sticks = {"exact": ex}
for k in (2, 3, 4):
    B = to_e(bases[k]); Bw = B.conj() * W0[:, None]; g = Bw.T @ B; L = Bw.T @ ((-1j * De)[:, None] * B)
    Cc = np.linalg.cholesky(0.5 * (g + g.conj().T)); Ci = np.linalg.inv(Cc)
    Om = Ci @ L @ Ci.conj().T; anti = np.linalg.norm(Om + Om.conj().T) / np.linalg.norm(Om)
    w_, u = np.linalg.eigh(1j * 0.5 * (Om - Om.conj().T))
    m_ = Ci @ (Bw.T @ mu_e.reshape(-1)); c0 = Ci @ (Bw.T @ dK0)
    amp = -(m_.conj() @ u) * (u.conj().T @ c0); st = {}
    for wj, aj in zip(w_, amp):
        if abs(wj) > 1e-6: st[round(abs(wj), 3)] = st.get(round(abs(wj), 3), 0) + abs(aj)
    sticks[k] = st
    show("ME k = %d" % k if k < 4 else "full space (check)", st, "| generator anti-Hermitian to %.0e; cond(KM Gram) %.1e" % (anti, np.linalg.cond(g)))
np.save("results/me_sticks_H4.npy", sticks, allow_pickle=True)

# ---------------------------------------------------------------- (2) propagation
Tn = lambda a: torch.as_tensor(a, dtype=C, device=dev)
Ht, Mut = Tn(Hs), Tn(Mu); cone_t = {c: Tn(v) for c, v in cone_ops.items()}
Uk = sla.expm(-1j * 0.3 * Mu); K_init = beta * Uk @ Hs @ Uk.conj().T; K_init = 0.5 * (K_init + K_init.conj().T)
def state(K):
    kk, U = torch.linalg.eigh(K); p = torch.softmax(-kk, 0); return kk, U, p
def make_rate(Bt):
    r = Bt.shape[0]
    def rate(K):
        kk, U, p = state(K); Uh = U.conj().T
        Tt = Uh @ (-1j * (Ht @ K - K @ Ht)) @ U; Be = Uh @ Bt @ U
        d = kk[:, None] - kk[None, :]; s_ = d.abs() < 1e-9
        Wm = torch.where(s_, p[:, None].expand(n, n), (p[None, :] - p[:, None]) / torch.where(s_, torch.ones_like(d), d))
        Bw = (Be.conj() * Wm).reshape(r, -1); g = Bw @ Be.reshape(r, -1).T; c = torch.linalg.solve(g, Bw @ Tt.reshape(-1))
        Kd = torch.einsum("i,iab->ab", c, Bt); return 0.5 * (Kd + Kd.conj().T)
    return rate
def diag(K):
    kk, U, p = state(K); rho = (U * p) @ U.conj().T
    mins = [float(torch.linalg.eigvalsh(torch.einsum("ab,ijba->ij", rho, cone_t[c])).min()) for c in "DQG"]
    return float(torch.trace(rho @ Mut).real), mins, float(torch.trace(rho @ Ht).real), float(-(p * torch.log(p)).sum())
dt = 0.02; out = {}
# exact reference in the same conventions
U1 = sla.expm(-1j * 0.1 * Hs); rho = Uk @ ((Ue * p0) @ Ue.conj().T) @ Uk.conj().T; mex = []; cex = np.full(3, np.inf)
for i in range(int(round(T2 / 0.1)) + 1):
    mex.append(np.trace(rho @ Mu).real)
    if i % 5 == 0: cex = np.minimum(cex, [np.linalg.eigvalsh(np.einsum("ab,ijba->ij", rho, cone_ops[c])).min() for c in "DQG"])
    rho = U1 @ rho @ U1.conj().T
mex = np.array(mex); out["exact"] = mex
print("\n=== (2) propagation from the kicked (0.3) FCI Gibbs state, RK4 dt = %.2f" % dt)
print("  exact: min eig D/Q/G over run %.2e %.2e %.2e (same convention as below)" % tuple(cex), flush=True)
for k, Tend in ((2, T2), (3, T3)):
    Bt = Tn(bases[k].T.reshape(-1, n, n)); f = make_rate(Bt); K = Tn(K_init); t0 = time.time()
    mu, mins, E, Sx = [], np.full(3, np.inf), [], []
    for i in range(int(round(Tend / dt)) + 1):
        if i % 5 == 0:
            m_, mn, e_, s_ = diag(K); mu.append(m_); E.append(e_); Sx.append(s_); mins = np.minimum(mins, mn)
            if not np.isfinite(m_): print("  DIVERGED at t = %.1f" % (i * dt)); break
        k1 = f(K); k2 = f(K + 0.5 * dt * k1); k3 = f(K + 0.5 * dt * k2); k4 = f(K + dt * k3); K = K + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    mu = np.array(mu); out["ME%d" % k] = mu; err = lambda a, b: np.sqrt(np.mean((mu[int(a * 10):int(b * 10)] - mex[int(a * 10):int(b * 10)]) ** 2)) if len(mu) >= int(b * 10) else float("nan")
    print("  ME k = %d, T = %.0f: dipole rms err 0-5 %.5f | 0-25 %.5f | 25-50 %.5f | 100-200 %.5f || min eig D/Q/G %.2e %.2e %.2e | "
          "max |E - E0| %.1e Ha | max |S - S0| %.1e | |K| %.2f -> %.2f | %.0fs" % (k, Tend, err(0, 5), err(0, 25), err(25, 50), err(100, 200), *mins,
          np.abs(np.array(E) - E[0]).max(), np.abs(np.array(Sx) - Sx[0]).max(), float(torch.linalg.norm(Tn(K_init))), float(torch.linalg.norm(K)), time.time() - t0), flush=True)
    np.save("results/me_propagate_H4.npy", out, allow_pickle=True)
