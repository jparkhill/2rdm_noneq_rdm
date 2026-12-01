"""Tensor (polynomial-cost) implementation of the generator flow with the Gaussian-reference projector.
State: vacuum-ordered coefficients (k0, k1, x) of K = k0 + sum k1_pq a+_p a_q + 1/4 sum x[p,t,q,u] a+_p a+_t a_u a_q;  rho = exp(-K)/Z.
Reference: n = 1/(exp(f)+1), f_pq = k1_pq + sum_tu x[p,t,q,u] <a+_t a_u>_ref (self-consistent; <a+_t a_u>_ref = n_ut).
EOM: dK/dt = P( -i[H,K] ), P = drop the three-body part normal-ordered relative to the reference.  Evaluated with the normal-ordered two-body
commutator formulas in the eigenbasis of f (occupations n_k diagonal); cost M^6 (two-index contractions of V with x).
usage: tools/dual_tensor.py check [beta] [g]   |   tools/dual_tensor.py prop [beta] [g] [kick] [T] [dt]"""
import sys, time, runpy, numpy as np, torch
MODE = sys.argv[1]; argv = list(sys.argv); sys.argv = [argv[0], "none"] + argv[2:4]; D = runpy.run_path("tools/dual_fock.py"); sys.argv = argv
M, h, V, mu1, beta, g_, mu = D["M"], D["h"], D["V"], D["mu1"], D["beta"], D["g_"], D["mu"]
Cx = torch.complex128; T = lambda a: torch.as_tensor(np.asarray(a), dtype=Cx); hT, VT, I8 = T(h), T(g_ * V), torch.eye(M, dtype=Cx)
def hf_ref(k1, x, n0=None, tol=1e-13):                   # n[t,u] = <a+_t a_u> of exp(-f)/Z
    n = 0.5 * I8 if n0 is None else n0
    for it in range(1000):
        f = k1 + torch.einsum("ptqu,tu->pq", x, n); f = 0.5 * (f + f.conj().T); e, U = torch.linalg.eigh(f); nn = ((U * (1 / (torch.exp(e) + 1)).to(Cx)) @ U.conj().T).T
        d = float((nn - n).abs().max()); n = 0.5 * n + 0.5 * nn
        if d < tol: break
    return f, n, e, U
r1 = lambda o, U: U.conj().T @ o @ U
r2 = lambda x, U: torch.einsum("pk,tl,ptqu,qm,un->klmn", U.conj(), U.conj(), x, U, U)
def comm_no(A1, A2, B1, B2, n):                          # [A, B] truncated at normal-ordered rank 2; n = occupations (diagonal reference)
    nb = 1 - n; dn = n[:, None] - n[None, :]; asym = lambda X: X - X.transpose(0, 1) - X.transpose(2, 3) + X.transpose(0, 1).transpose(2, 3)
    def one_two(A1, B2):                                 # [A1, B2] -> (1-body, 2-body)
        c1 = torch.einsum("ab,ab,biaj->ij", dn.to(Cx), A1, B2)
        c2 = torch.einsum("ia,ajkl->ijkl", A1, B2) - torch.einsum("ja,aikl->ijkl", A1, B2) - torch.einsum("ak,ijal->ijkl", A1, B2) + torch.einsum("al,ijak->ijkl", A1, B2); return c1, c2
    C0 = torch.einsum("ij,ji,ij->", A1, B1, dn.to(Cx)); C1 = A1 @ B1 - B1 @ A1
    a, b = one_two(A1, B2); C1 = C1 + a; C2 = b; a, b = one_two(B1, A2); C1 = C1 - a; C2 = C2 - b
    w4 = (n[:, None, None, None] * n[None, :, None, None] * nb[None, None, :, None] * nb[None, None, None, :]).to(Cx)
    C0 = C0 + 0.25 * (torch.einsum("ijkl,ijkl,klij->", w4, A2, B2) - torch.einsum("ijkl,ijkl,klij->", w4, B2, A2))
    w3 = (n[:, None, None] * n[None, :, None] * nb[None, None, :] + nb[:, None, None] * nb[None, :, None] * n[None, None, :]).to(Cx)
    C1 = C1 + 0.5 * (torch.einsum("abc,ciab,abcj->ij", w3, A2, B2) - torch.einsum("abc,ciab,abcj->ij", w3, B2, A2))
    wpp = (1 - n[:, None] - n[None, :]).to(Cx)
    C2 = C2 + 0.5 * (torch.einsum("ab,ijab,abkl->ijkl", wpp, A2, B2) - torch.einsum("ab,ijab,abkl->ijkl", wpp, B2, A2))
    C2 = C2 + SGN * asym(torch.einsum("ab,aibk,bjal->ijkl", dn.to(Cx), A2, B2)); return C0, C1, C2
SGN = 1.0
def rate(k0, k1, x, n0=None):
    f, n, e, U = hf_ref(k1, x, n0); occ = 1 / (torch.exp(e) + 1); F = hT + torch.einsum("ptqu,tu->pq", VT, n)
    C0, C1, C2 = comm_no(r1(F, U), r2(VT, U), r1(f, U), r2(x, U), occ); Uc = U.conj().T
    C1 = -1j * (U @ C1 @ Uc); C2 = -1j * r2(C2, Uc); C0 = -1j * C0
    return (C0 - (C1 * n).sum() + 0.5 * torch.einsum("ptqu,pq,tu->", C2, n, n)).real, C1 - torch.einsum("ptqu,tu->pq", C2, n), C2, n
if MODE == "check":
    tn, Hb, comm, from_c, coords, c0, vac, weights, gram, inner, rot, ref_blocks, full, K0, Mub = [D[k] for k in "tn Hb comm from_c coords c0 vac_coeffs weights gram inner rot ref_blocks full K0 Mub".split()]
    import scipy.linalg as sla
    Uk = [tn(sla.expm(-0.3j * m.cpu().numpy())) for m in Mub]; Kb = [u @ k @ u.conj().T for u, k in zip(Uk, K0)]; torch.manual_seed(0)
    c = coords(Kb); c = c + 0.05 * c.norm() / np.sqrt(len(c)) * torch.randn_like(c); Kb = from_c(c); k0, k1, x = vac(Kb); k1T, xT = T(k1), T(x)
    f, n, e, U = hf_ref(k1T, xT); fb = ref_blocks(f.numpy()); eg, W, P = weights(fb); A, Ad = D["A"], D["Ad"]; rho = np.zeros((1 << M,) * 2, dtype=complex)
    for s, (kk, UU), p in zip(D["secs"], eg, P): rho[np.ix_(s, s)] = ((UU * p.to(UU.dtype)) @ UU.conj().T).cpu().numpy()
    n_fock = np.einsum("tab,ubc,ca->tu", Ad, A, rho, optimize=True); print("reference density: |n - <a+_t a_u>_Fock| = %.2e ; with the transposed convention %.2e" % (np.abs(n.numpy() - n_fock).max(), np.abs(n.numpy().T - n_fock).max()))
    Br, g = gram(eg, W); cd = torch.linalg.solve(g, inner(Br, W, rot(eg, comm(Hb, Kb)))[:, None])[:, 0]; d0, d1, d2 = vac(from_c(cd))
    for SGN in (1.0, -1.0):
        t0, t1, t2, _ = rate(torch.tensor(k0), k1T, xT); print("ph sign %+d: rate error vs Fock-space projection  0-body %.2e  1-body %.2e (norm %.2e)  2-body %.2e (norm %.2e)" % (SGN, abs(float(t0) - d0), np.abs(t1.numpy() - d1).max(), np.abs(d1).max(), np.abs(t2.numpy() - d2).max(), np.abs(d2).max()))
if MODE == "prop":
    import scipy.linalg as sla
    KICK = float(argv[4]) if len(argv) > 4 else 0.3; TT = float(argv[5]) if len(argv) > 5 else 200.0; dt = float(argv[6]) if len(argv) > 6 else 0.05
    A, Ad, P2, P2d, Hf, Muf, Nop, cones, K0, full, vac = [D[k] for k in "A Ad P2 P2d Hf Muf Nop cones K0 full vac_coeffs".split()]; dim = 1 << M
    AdT, AT, P2T, P2dT = T(Ad), T(A), T(P2), T(P2d); Uk = sla.expm(-1j * KICK * Muf); K0f = full(K0); Kk = Uk @ K0f @ Uk.conj().T
    def vacf(K):                                         # vacuum-ordered coefficients of a full Fock-space matrix
        v1, v2 = D["v1"], D["v2"]; k0 = K[0, 0].real; k1 = v1 @ K @ v1.T - k0 * np.eye(M); K2 = (v2 @ K @ v2.T).reshape(M, M, M, M); E = np.eye(M)
        x = K2 - k0 * (np.einsum("pq,tu->ptqu", E, E) - np.einsum("pu,tq->ptqu", E, E)) - (np.einsum("pq,tu->ptqu", k1, E) - np.einsum("pu,tq->ptqu", k1, E) + np.einsum("pq,tu->ptqu", E, k1) - np.einsum("pu,tq->ptqu", E, k1)); return torch.tensor(k0), T(k1), T(x)
    def rdm(rho):
        r_ = T(rho); g1 = torch.einsum("pab,qbc,ca->pq", AdT, AT, r_); X = torch.einsum("jbc,ca->jba", P2T, r_); return g1.numpy(), torch.einsum("iab,jba->ij", P2dT, X).reshape(M, M, M, M).numpy()
    def Kfull(k0, k1, x): return (k0 * torch.eye(dim, dtype=Cx) + torch.einsum("pq,pab,qbc->ac", k1, AdT, AT) + 0.25 * torch.einsum("iab,ibc->ac", P2dT, torch.einsum("ij,jbc->ibc", x.reshape(M * M, M * M), P2T))).numpy()
    def readout1(k1, x, n0):
        f, n, e, U = hf_ref(k1, x, n0); xp = r2(x, U); e = e.numpy(); ln, lb = -np.logaddexp(0, e), -np.logaddexp(0, -e)
        lnA = ln[:, None, None, None] + ln[None, :, None, None] + lb[None, None, :, None] + lb[None, None, None, :]; lnB = lb[:, None, None, None] + lb[None, :, None, None] + ln[None, None, :, None] + ln[None, None, None, :]
        d = np.abs(lnB - lnA); w = np.exp(np.maximum(lnA, lnB)) * np.where(d < 1e-6, 1 - d / 2, -np.expm1(-d) / np.where(d < 1e-6, 1, d)); lam = r2(-T(w) * xp, U.conj().T).numpy(); g1 = n.numpy()
        return g1, np.einsum("pq,tu->ptqu", g1, g1) - np.einsum("pu,tq->ptqu", g1, g1) + lam
    En = lambda g1, g2: float(np.real((h * g1).sum() + 0.25 * g_ * (V * g2).sum())); dip = lambda g1: float(np.real((mu1 * g1).sum()))
    def observe(s, n0):
        K = Kfull(*s); K = 0.5 * (K + K.conj().T); w, U = np.linalg.eigh(K); p = np.exp(-(w - w[0])); p /= p.sum(); g1, g2 = rdm((U * p) @ U.conj().T); a1, a2 = readout1(s[1], s[2], n0)
        return [dip(g1), En(g1, g2), float(-(p * np.log(np.clip(p, 1e-300, None))).sum()), float(np.real(np.trace(g1))), *cones(g1, g2), dip(a1), *cones(a1, a2), En(a1, a2), float(np.sqrt(abs(s[0]) ** 2 + (s[1].abs() ** 2).sum() + 0.25 * (s[2].abs() ** 2).sum()))]
    eH, UH = np.linalg.eigh(Hf); pw = np.exp(-beta * ((eH - mu * np.diag(Nop)[np.argmax(np.abs(UH), 0)]))); r0 = sla.expm(-K0f); r0 = Uk @ (r0 / np.trace(r0)) @ Uk.conj().T; r0e = UH.conj().T @ r0 @ UH
    def exact_at(t): ph = np.exp(-1j * eH * t); g1, g2 = rdm(UH @ (ph[:, None] * r0e * ph.conj()[None, :]) @ UH.conj().T); return [dip(g1), *cones(g1, g2)]
    s = vacf(Kk); nref = None; add = lambda s, d, a: (s[0] + a * d[0], s[1] + a * d[1], s[2] + a * d[2])
    nst = int(round(TT / dt)); every = max(1, int(round(0.5 / dt))); t0 = time.time(); obs = [observe(s, None)]; ex = [exact_at(0.0)]; ts = [0.0]; nrm0 = obs[0][-1]
    print("tensor prop G: beta %g g %g kick %g T %g dt %g; t = 0: dipole %.5f (exact %.5f) E %.6f S %.5f" % (beta, g_, KICK, TT, dt, obs[0][0], ex[0][0], obs[0][1], obs[0][2]), flush=True)
    for i in range(1, nst + 1):
        *a, nref = rate(*s, nref); *b, _ = rate(*add(s, a, 0.5 * dt), nref); *c, _ = rate(*add(s, b, 0.5 * dt), nref); *d, _ = rate(*add(s, c, dt), nref); s = add(add(add(add(s, a, dt / 6), b, dt / 3), c, dt / 3), d, dt / 6)
        if not torch.isfinite(s[2]).all() or float(s[2].abs().max()) > 1e6: print("DIVERGED at t = %.2f" % (i * dt)); break
        if i % every == 0: ts.append(i * dt); obs.append(observe(s, nref)); ex.append(exact_at(i * dt))
        if i % (50 * every) == 0 or i == nst:
            o = np.array(obs); e_ = np.array(ex); print("  t = %5.0f: max|E-E0| %.1e  max|S-S0| %.1e  |K|/|K0| %.4f  dipole rms err (exact readout) %.4f, (1st-order readout) %.4f  [exact signal rms %.4f]  min eig D/Q/G exact-readout %.1e %.1e %.1e | 1st-order %.1e %.1e %.1e | exact dyn %.1e %.1e %.1e  (%.0fs)" % (
                i * dt, np.abs(o[:, 1] - o[0, 1]).max(), np.abs(o[:, 2] - o[0, 2]).max(), o[-1, -1] / nrm0, np.sqrt(np.mean((o[:, 0] - e_[:, 0]) ** 2)), np.sqrt(np.mean((o[:, 7] - o[:, 7].mean() - e_[:, 0] + e_[:, 0].mean()) ** 2)), np.std(e_[:, 0]),
                *o[:, 4:7].min(0), *o[:, 8:11].min(0), *e_[:, 1:4].min(0), time.time() - t0), flush=True)
    np.savez("results/dual_tensor_prop_b%g_g%g_k%g_dt%g.npz" % (beta, g_, KICK, dt), t=np.array(ts), obs=np.array(obs), exact=np.array(ex))
