#!/usr/bin/env python3
"""XR congruence form and positivity for a TRUNCATED exponential parametrisation rho = exp(-K)/Z  (exact check, H4).

Parametrisation: K Hermitian, restricted to V_k = span of <= k-body operators on the N-electron sector.
Truncated EOM:   dK/dt = P_k(-i[H,K]),  E := (1 - P_k)(-i[H,K])  the discarded (k+1)-body remainder (Hermitian).
Claims checked (derivation in docs/XR-EXPFAMILY.md):
 (A) drho/dt = G rho + rho G^dag,  G = -iH + Et/2,  Et = int_0^1 rho^s (E - <E>) rho^-s ds   (non-Hermitian)
     i.e. rho(t) = W rho(0) W^dag: a congruence of the N-body state by ONE Fock-space generator G.
 (B) every cone c in {D, Q, G(ph)} (operators O^c_I = a a, a+ a+, a+ a) has Xdot_c = i(S_c^dag X_c - X_c S_c) with
     S_c = i X_c^+ B_c,  B_c[I,J] = Tr(rho O_I^dag O_J G): the three XR generators are compressions of the same G.
 (C) with P_k orthogonal in the Kubo-Mori metric at rho, Tr(Et rho O) = 0 for every O in V_k: the truncation term
     drops out of every <= k-body expectation value; energy and entropy are conserved; the gamma_k rate is the exact
     rank-k EOM evaluated in the state exp(-K)/Z (maximum-entropy closure).  With the Hilbert-Schmidt metric none of
     this holds.
Two adjacent ranks: k = 1 (cones gamma_1, 1 - gamma_1) and k = 2 (D, Q, G).  State: K(0) = beta * Uk K_k Uk^dag + a
random k-body Hermitian perturbation (so that it is not stationary and not special), beta = 2 (kT = 0.5).
usage: tools/xr_expfamily.py"""
import sys, itertools
import numpy as np, scipy.linalg as sla
sys.path.insert(0, "."); sys.path.insert(0, "tools")
import rank3_flow as r3
S = r3.system("H4"); M, N, dets, Hs, Mu = (S[k] for k in ("M", "N", "dets", "Hs", "Mu"))
A = r3.fock_annihilators(M, device="cpu").numpy().real; Ad = A.transpose(0, 2, 1)
n = len(dets); sec = lambda O: O[np.ix_(dets, dets)]
pairs = list(itertools.combinations(range(M), 2))
Apair = [A[v] @ A[p] for p, v in pairs]                                   # A_I = a_v a_p  (N -> N-2)
ops = {"D": Apair, "Q": [a.T for a in Apair], "G": [Ad[q] @ A[p] for p in range(M) for q in range(M)],
       "g1": [A[p] for p in range(M)], "1-g1": [Ad[p] for p in range(M)]}
gram_ops = {c: np.array([[sec(a.T @ b) for b in L] for a in L]) for c, L in ops.items()}      # O_I^dag O_J on the sector
one = [sec(Ad[p] @ A[q]) for p in range(M) for q in range(M)]
two = [gram_ops["D"][i, j] for i in range(len(pairs)) for j in range(len(pairs))]
def basis(k):
    L = [np.eye(n)] + one + (two if k >= 2 else [])
    return np.array([o.reshape(-1) for o in L]).T.astype(complex)          # (n^2, n_ops)
rng = np.random.default_rng(0)
def herm_in(Bk):
    c = rng.standard_normal(Bk.shape[1]); X = (Bk @ c).reshape(n, n); return 0.5 * (X + X.conj().T)
def project(Bk, Xop, wgt):
    """orthogonal projection of operator Xop onto span(Bk) in the metric (A;B) = sum_ab w_ab conj(A_ab) B_ab
    (matrix elements in the eigenbasis of K)."""
    sw = np.sqrt(wgt).reshape(-1); c = np.linalg.lstsq(Bk * sw[:, None], Xop.reshape(-1) * sw, rcond=1e-12)[0]
    return (Bk @ c).reshape(n, n)
Uk = sla.expm(-1j * 0.3 * Mu); beta = 2.0
for k in (1, 2):
    Bk = basis(k)
    K0 = project(Bk, Hs.astype(complex), np.ones((n, n))) if k == 1 else Hs.astype(complex)
    K = beta * Uk @ K0 @ Uk.conj().T + 0.3 * herm_in(Bk) / np.linalg.norm(herm_in(Bk)) * np.linalg.norm(K0)
    K = project(Bk, K, np.ones((n, n))); K = 0.5 * (K + K.conj().T)        # K in V_k (HS projection is exact here: V_k is closed under one-body rotations)
    kk, U = np.linalg.eigh(K); p = np.exp(-(kk - kk.min())); p /= p.sum(); rho = (U * p) @ U.conj().T
    eb = lambda X: U.conj().T @ X @ U; ob = lambda X: U @ X @ U.conj().T
    Bk_e = np.array([eb(Bk[:, i].reshape(n, n)).reshape(-1) for i in range(Bk.shape[1])]).T
    dk = kk[:, None] - kk[None, :]; small = np.abs(dk) < 1e-10
    wKM = np.where(small, p[:, None], (p[None, :] - p[:, None]) / np.where(small, 1, dk))        # int_0^1 p_a^(1-s) p_b^s ds
    fE = np.where(small, 1.0, (1 - np.exp(-dk)) / np.where(small, 1, dk))                         # int_0^1 e^{-s(k_a-k_b)} ds
    Kex = -1j * (Hs @ K - K @ Hs)
    ev = lambda O: np.trace(rho @ O)
    print("\n===== k = %d : K in V_%d (dim %d of %d), rho = exp(-K)/Z, min eig rho %.2e, |[H,K]|/|K| %.3f" %
          (k, k, np.linalg.matrix_rank(Bk, tol=1e-9), n * n, p.min(), np.linalg.norm(Kex) / np.linalg.norm(K)))
    for metric, wgt in (("Kubo-Mori", wKM), ("Hilbert-Schmidt", np.ones((n, n)))):
        Kdot = ob(project(Bk_e, eb(Kex), wgt)); Kdot = 0.5 * (Kdot + Kdot.conj().T); E = Kex - Kdot
        dE = E - ev(E) * np.eye(n); Et = ob(eb(dE) * fE); G = -1j * Hs + 0.5 * Et
        rd = G @ rho + rho @ G.conj().T
        eps = 1e-5; f = lambda s: (lambda m: m / np.trace(m))(sla.expm(-(K + s * Kdot)))
        rd_fd = (f(eps) - f(-eps)) / (2 * eps)
        print("  [%s projection]  |E|/|[H,K]| %.3f" % (metric, np.linalg.norm(E) / np.linalg.norm(Kex)))
        print("    (A) |drho(formula) - drho(finite diff)|/|drho| %.1e ; |Et rho - rho Et^dag| %.1e ; Tr drho %.1e"
              % (np.linalg.norm(rd - rd_fd) / np.linalg.norm(rd_fd), np.linalg.norm(Et @ rho - rho @ Et.conj().T), abs(np.trace(rd))))
        print("    (C) max_O in V_k |Tr(Et rho O)| %.1e ; dE/dt %.1e ; dS/dt = Tr(drho K) %.1e"
              % (np.abs(Bk.T @ (Et @ rho).T.reshape(-1)).max(), np.trace(rd @ Hs).real, np.trace(rd @ K).real))
        for c in (("g1", "1-g1") if k == 1 else ("D", "Q", "G")):
            GO = gram_ops[c]; X = np.einsum("ab,ijba->ij", rho, GO); Xd = np.einsum("ab,ijba->ij", rd_fd, GO)
            Bc = np.einsum("ab,ijba->ij", G @ rho, GO)
            x, V_ = np.linalg.eigh(X); keep = x > 1e-10 * x.max(); Xp = (V_[:, keep] / x[keep]) @ V_[:, keep].conj().T
            Sc = 1j * Xp @ Bc; XR = 1j * (Sc.conj().T @ X - X @ Sc)
            Xd_liou = np.einsum("ab,ijba->ij", -1j * (Hs @ rho - rho @ Hs), GO)
            Gam = 1j * (Sc - Sc.conj().T); gs = np.linalg.eigvalsh(0.5 * (Gam + Gam.conj().T))
            print("    (B) cone %-5s min eig X %.2e | |Xdot - i(S^dag X - X S)|/|Xdot| %.1e | range defect |(1-XX^+)B|/|B| %.1e | "
                  "|Xdot - Liouville rate at rho|/|Xdot| %.1e | Gamma_c = i(S - S^dag): eig range [%+.2e, %+.2e]"
                  % (c, x.min(), np.linalg.norm(Xd - XR) / np.linalg.norm(Xd), np.linalg.norm(Bc - X @ Xp @ Bc) / np.linalg.norm(Bc),
                     np.linalg.norm(Xd - Xd_liou) / np.linalg.norm(Xd), gs.min(), gs.max()))
