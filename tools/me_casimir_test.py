"""Does linear stability at Gibbs need the Casimir structure  J = Pi * G  (Pi anti-Hermitian, G Hermitian positive)?

Linearised rank-k closure at the FCI Gibbs state rho0 (H4, kT = 0.5, N = 4 sector, n = 70), gamma-picture:
    d(dgamma)/dt = J dgamma,   J = A Lift,   A_I(sigma) = -i Tr(B_I^dag [H, sigma]),
    Lift : dgamma -> d(sigma) is the closure's reconstruction of the many-body operator from the rank-<=k data.
Maximum entropy:  Lift_ME = Omega B g^-1  (Omega = Kubo-Mori superoperator, g = B^dag Omega B),  J_ME = Pi0 g^-1,
    Pi0_IJ = -i T Tr(rho0 [B_I^dag, B_J])  anti-Hermitian.
Perturbations, all contraction-consistent (they change only what rank <= k cannot see) and Hermiticity-preserving:
  (1) generic:      Lift_ME + E,  E = P_perp R B, R random superoperator, |E| = eps |P_perp Lift_ME|
  (2a) new entropy: J = Pi0 (g^-1 + eps |g^-1| Sym), Sym random Hermitian  (a different concave S~)
  (2b) new gamma_{k+1} at Gibbs: Pi0 built from rho0 + tau, tau Hermitian in V_k^perp with Tr(tau [B_I^dag, H]) = 0
       (Gibbs stays a fixed point), |tau| = eps |P_perp rho0|
usage: tools/me_casimir_test.py"""
import sys, itertools, numpy as np, torch
sys.path.insert(0, "."); sys.path.insert(0, "tools")
import rank3_flow as r3
dev = "cuda"; S = r3.system("H4"); M, N, dets, es, Ue = (S[k] for k in ("M", "N", "dets", "es", "Ue"))
A_ = r3.fock_annihilators(M, device="cpu").numpy().real; n = len(dets); beta = 2.0; T = 1 / beta
def gram_sector(L):
    Z = np.array([o[:, dets] for o in L]); Zd = np.array([o.T[dets, :] for o in L]); return np.einsum("ifa,jag->ijfg", Zd, Z, optimize=True)
def onb(G4):
    X = torch.as_tensor(G4.reshape(-1, n * n).T, dtype=torch.float64, device=dev); w, v = torch.linalg.eigh(X.T @ X); keep = w > 1e-12 * w.max()
    return ((X @ v[:, keep]) / w[keep].sqrt()).cpu().numpy().astype(complex)
pairs = list(itertools.combinations(range(M), 2)); triples = list(itertools.combinations(range(M), 3))
bases = {2: onb(gram_sector([A_[v] @ A_[p] for p, v in pairs])), 3: onb(gram_sector([A_[w] @ A_[v] @ A_[p] for p, v, w in triples]))}
to_e = lambda B: np.einsum("ap,pqi,qb->abi", Ue.conj().T, B.reshape(n, n, -1), Ue).reshape(n * n, -1)
p0 = np.exp(-beta * (es - es[0])); p0 /= p0.sum(); k0 = beta * es; dk = k0[:, None] - k0[None, :]; sm = np.abs(dk) < 1e-10
W0 = np.where(sm, p0[:, None], (p0[None, :] - p0[:, None]) / np.where(sm, 1, dk)).reshape(-1); De = (es[:, None] - es[None, :]).reshape(-1)
swap = np.arange(n * n).reshape(n, n).T.reshape(-1)                 # vec(X^dag) = conj(vec X)[swap]
def herm_pres(R): return 0.5 * (R + R.conj()[np.ix_(swap, swap)])   # superoperator commuting with the dagger
def eig(J):
    w = torch.linalg.eigvals(torch.as_tensor(J, dtype=torch.complex128, device=dev)).cpu().numpy(); return w.real.max(), int((w.real > 1e-8).sum())
rng = np.random.default_rng(0); crand = lambda *s: rng.standard_normal(s) + 1j * rng.standard_normal(s)
for k in (2, 3):
    B = to_e(bases[k]); r = B.shape[1]; Bw = B.conj() * W0[:, None]; g = Bw.T @ B; g = 0.5 * (g + g.conj().T); gi = np.linalg.inv(g)
    Aop = B.conj().T * (-1j * De)[None, :]                          # A = B^dag ad
    Lift = (W0[:, None] * B) @ gi; J0 = Aop @ Lift
    Pperp = lambda X: X - B @ (B.conj().T @ X)
    B3 = B.reshape(n, n, r); rho0 = np.diag(p0).astype(complex)
    def Pi(sig):                                                    # -i T Tr(sig [B_I^dag, B_J])
        Cm = (np.einsum("abj,bc->acj", B3, sig, optimize=True) - np.einsum("ab,bcj->acj", sig, B3, optimize=True)).reshape(n * n, r)
        return -1j * T * (B.conj().T @ Cm)
    P0 = Pi(rho0); print("\n=== rank k = %d: dim V_k = %d, invisible dim = %d" % (k, r, n * n - r))
    print("  checks: |J_ME - Pi0 g^-1|/|J_ME| = %.1e, Pi0 anti-Hermitian to %.1e, consistency |B^dag Lift - 1| = %.1e, max Re eig J_ME = %.1e" % (
        np.linalg.norm(J0 - P0 @ gi) / np.linalg.norm(J0), np.linalg.norm(P0 + P0.conj().T) / np.linalg.norm(P0), np.linalg.norm(B.conj().T @ Lift - np.eye(r)), eig(J0)[0]), flush=True)
    nJ = np.linalg.norm(J0, 2); nperp = np.linalg.norm(Pperp(Lift))
    print("  (1) generic consistent perturbation of the invisible response; eps = |E| / |P_perp Lift_ME|; |J_ME|_2 = %.3f" % nJ)
    for seed in range(2):
        E = Pperp(herm_pres(crand(n * n, n * n)) @ B); E /= np.linalg.norm(E); dJ = Aop @ E
        for eps in (1e-3, 1e-2, 1e-1):
            mx, cnt = eig(J0 + eps * nperp * dJ)
            print("      seed %d eps %.0e: |dJ|/|J| %.1e  max growth rate %.3e /a.u.  growing modes %d of %d" % (seed, eps, eps * nperp * np.linalg.norm(dJ, 2) / nJ, mx, cnt, r), flush=True)
    print("  (2a) J = Pi0 (g^-1 + eps |g^-1|_2 Sym): another concave entropy")
    R = herm_pres(crand(n * n, n * n)); Sym = B.conj().T @ (R + R.conj().T) @ B; Sym /= np.linalg.norm(Sym, 2); ng = np.linalg.norm(gi, 2)
    for eps in (1e-3, 1e-2, 1e-1, 1.0):
        Gt = gi + eps * ng * Sym; mx, cnt = eig(P0 @ Gt)
        print("      eps %.0e: min eig G~ / min eig g^-1 = %+.3f  max growth rate %.3e  growing modes %d" % (eps, np.linalg.eigvalsh(0.5 * (Gt + Gt.conj().T)).min() / np.linalg.eigvalsh(gi).min(), mx, cnt), flush=True)
    print("  (2b) Pi0 from rho0 + tau, tau invisible to rank k, Gibbs kept a fixed point")
    u, s, vh = np.linalg.svd(B, full_matrices=True); Cb = u[:, r:]            # basis of V_k^perp
    u2, s2, v2 = np.linalg.svd(Aop @ Cb, full_matrices=True); nul = v2[(s2 > 1e-10 * s2.max()).sum():].conj().T
    print("      dimension of admissible tau space: %d" % nul.shape[1])
    if nul.shape[1]:
        tv = (Cb @ (nul @ crand(nul.shape[1]))).reshape(n, n); tau = tv + tv.conj().T; tau /= np.linalg.norm(tau)
        print("      tau checks: |P_V tau| %.1e, static rate |A tau| %.1e" % (np.linalg.norm(B.conj().T @ tau.reshape(-1)), np.linalg.norm(Aop @ tau.reshape(-1))))
        nr = np.linalg.norm(Pperp(rho0.reshape(-1, 1)))
        for eps in (1e-2, 1e-1, 1.0):
            sig = rho0 + eps * nr * tau; Pt = Pi(sig); mx, cnt = eig(Pt @ gi)
            print("      eps %.0e: |Pi~ - Pi0|/|Pi0| %.1e  min eig(rho0 + tau) %+.2e  max growth rate %.3e  growing modes %d" % (eps, np.linalg.norm(Pt - P0) / np.linalg.norm(P0), np.linalg.eigvalsh(sig).min(), mx, cnt), flush=True)
