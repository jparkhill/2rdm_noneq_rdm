"""(a) True fixed points at weak bath, by continuation in eta + Newton (no long relaxation).
Exact: self-consistent null vector of the Davies-in-f Liouvillian on the 70-dim sector.
Closure: Newton on the extended (X, delta) flow F0 + delta + D2, least-squares steps (trace is a null direction)."""
import os, sys, time
S = sys.argv[1]; sys.argv = [sys.argv[0], S]
src = open(S + "/thermal_pole_diag.py").read()
exec(src.split("# ---------------- peaks of the stored")[0])
exec(src.split("# ---------------- closure Jacobian at its fixed point")[1].split("f0 = Fext(y0)")[0])
from bath_rank2 import davies_onebody
n = len(dets); Epq = np.array([[sector_op_general(np.eye(M)[:, [p]] @ np.eye(M)[[q], :] + 0j, M, dets) for q in range(M)] for p in range(M)]).reshape(M * M, n, n)
Tt = lambda a: torch.as_tensor(a, dtype=C, device=dev); Epq_t = Tt(Epq); I_t = torch.eye(n, dtype=C, device=dev); Hs_t = Tt(Hs)
def exact_fp(rho, eta, iters=60):
    br.ETA = eta
    for it in range(iters):
        g1 = np.einsum("kij,ji->k", Epq, rho).reshape(M, M); f = h + np.einsum("prqs,rs->pq", V, g1)
        jumps, _ = davies_onebody(f, A1, kT, M)
        Lv = -1j * (torch.kron(Hs_t, I_t) - torch.kron(I_t, Hs_t.T.contiguous()))
        for g_, l, wv in jumps:
            L = torch.einsum("k,kab->ab", Tt(l.reshape(-1)), Epq_t); LdL = L.conj().T @ L
            Lv += g_ * (torch.kron(L.contiguous(), L.conj().contiguous()) - 0.5 * torch.kron(LdL, I_t) - 0.5 * torch.kron(I_t, LdL.T.contiguous()))
        A = torch.cat([Lv, I_t.reshape(1, -1) * 10.0]); b = torch.zeros(n * n + 1, dtype=C, device=dev); b[-1] = 10.0
        new = torch.linalg.lstsq(A, b[:, None]).solution[:, 0].reshape(n, n).cpu().numpy(); new = 0.5 * (new + new.conj().T)
        ch = np.linalg.norm(new - rho); rho = new
        if ch < 1e-11: break
    res = float(torch.linalg.norm(Lv @ Tt(rho).reshape(-1)))
    return rho, res, it + 1, ch
tvec = np.concatenate([hv(np.eye(nP)), np.zeros(n2)])      # tr X = N(N-1)
def closure_fp(y, eta, tol=1e-9, maxit=8):
    br.ETA = eta; Jm = None
    for it in range(maxit):
        f = Fext(y); nf = np.linalg.norm(f)
        print("      eta=%.1e newton %d |F| = %.2e" % (eta, it, nf), flush=True)
        if nf < tol: break
        if Jm is None or it % 3 == 0:
            Jm = np.zeros((2 * n2, 2 * n2)); e = 1e-5
            for k in range(2 * n2):
                d = np.zeros(2 * n2); d[k] = e; Jm[:, k] = (Fext(y + d) - Fext(y - d)) / (2 * e)
            Ja = np.vstack([Jm, tvec[None, :]]); Jp = np.linalg.pinv(Ja, rcond=1e-9)
        y = y - Jp @ np.concatenate([f, [tvec @ y - N * (N - 1)]])
    return y, Jm, np.linalg.norm(Fext(y))
rho = np.load("results/thermal_rho_fixedpoint_kT0.50.npy")
fpz = np.load("results/thermal_fixedpoint_kT0.50.npz")
y = np.concatenate([hv(th.to_mat2(up(fpz["g2"])).cpu().numpy()), hv(fpz["delta"])])
g2G = rdm_of_rho((Ue * w) @ Ue.conj().T, dets, M, 2); nG = np.linalg.norm(g2G)
out = {}
for eta in (0.05, 0.015, 0.005, 0.0015, 0.0005):
    t0 = time.time(); rho, res, its, ch = exact_fp(rho, eta)
    ev = np.linalg.eigvalsh(rho); g2r = rdm_of_rho(rho, dets, M, 2)
    print("eta=%.1e EXACT fixed point: %d self-consistency its (last change %.1e), |L rho| %.1e, min eig rho %.2e, E %.5f, |g2-Gibbs|/|Gibbs| %.4f  (%.0fs)"
          % (eta, its, ch, res, ev.min(), np.real(np.trace(Hs @ rho)), np.linalg.norm(g2r - g2G) / nG, time.time() - t0), flush=True)
    t0 = time.time(); y, Jm, nf = closure_fp(y, eta)
    g2c = th.from_mat2(up(hm(y[:n2]))).cpu().numpy(); Xc = hm(y[:n2])
    lam = np.linalg.eigvals(Jm) if Jm is not None else np.array([0.0])
    D, Q, G = th.cones(th.g1_of(up(g2c)), up(g2c)); mins = [float(torch.linalg.eigvalsh(0.5 * (P + P.conj().T)).min()) for P in (D, Q, G)]
    print("eta=%.1e CLOSURE fixed point: |F| %.1e, tr X/2 %.6f, min eig D/Q/G %.2e %.2e %.2e, |delta| %.4f, |g2-ref|/|Gibbs| %.4f, |g2-Gibbs|/|Gibbs| %.4f, max Re(lambda) of last Jacobian %.2e, |lambda|<1e-7: %d  (%.0fs)"
          % (eta, nf, np.real(np.trace(Xc)) / 2, *mins, np.linalg.norm(y[n2:]), np.linalg.norm(g2c - g2r) / nG, np.linalg.norm(g2c - g2G) / nG, lam.real.max(), (np.abs(lam) < 1e-7).sum(), time.time() - t0), flush=True)
    out["rho_%g" % eta] = rho; out["y_%g" % eta] = y
    np.savez(S + "/anneal_fixedpoints_tr.npz", **out)

# ---- at the weak-bath fixed points: closure linear-response lines vs exact sticks
br.ETA = 0.0005
Jm = np.zeros((2 * n2, 2 * n2)); e = 1e-5
for k in range(2 * n2):
    d = np.zeros(2 * n2); d[k] = e; Jm[:, k] = (Fext(y + d) - Fext(y - d)) / (2 * e)
np.save(S + "/J_weakbath_fp.npy", Jm)
lam, R = np.linalg.eig(Jm); Li = np.linalg.inv(R)
print("\nweak-bath closure fixed point: max Re(lambda) %.3e ; modes with Re > 1e-7: %d ; cond(R) %.1e" % (lam.real.max(), (lam.real > 1e-7).sum(), np.linalg.cond(R)))
mvec = np.concatenate([[np.einsum("pq,pq", mu1, th.g1_of(th.from_mat2(up(hm(np.eye(n2)[k])))).cpu().numpy()).real for k in range(n2)], np.zeros(n2)])
eps = 1e-4; u = sla.expm(-1j * eps * mu1); g2c = th.from_mat2(up(hm(y[:n2]))).cpu().numpy()
g2k = np.einsum("pa,vb,abcd,qc,wd->pvqw", u.conj(), u.conj(), g2c, u, u)
dx0 = np.concatenate([hv(th.to_mat2(up(g2k)).cpu().numpy()) - y[:n2], np.zeros(n2)]) / eps
st = (mvec @ R) * (Li @ dx0); o = [i for i in np.argsort(-np.abs(st)) if lam[i].imag > 1e-6][:14]
print("CLOSURE lines  w(amplitude at kick 0.3, damping):  " + "  ".join("%.3f(%.3f, %.0e)" % (lam[i].imag, 0.6 * abs(st[i]), -lam[i].real) for i in o))
exs = sticks(rho)
print("EXACT sticks   w(amplitude):  " + "  ".join("%.3f(%.3f)" % (om_, a_) for a_, om_, _ in exs[:14]))
