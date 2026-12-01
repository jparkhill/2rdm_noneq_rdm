"""Casimir-projected rank-2 closure with the PARAMETER-FREE second-order entropy.  H4, N = 4 sector, kT = 0.5.

Construction as in tools/casimir_closure.py (read its header).  Model entropy, in the natural-orbital basis of gamma_1
(occupations n_k, nbar_k = 1 - n_k; lambda' = lambda_2 transformed to that basis):
    S~ = S_1(gamma_1) - (1/2) sum_{k<l, m<n} |lambda'_{kl,mn}|^2 / w_{klmn},
    S_1 = -sum_k [n_k ln n_k + nbar_k ln nbar_k],
    w_{klmn} = L(n_k n_l nbar_m nbar_n, nbar_k nbar_l n_m n_n),   L(A, B) = (B - A)/(ln B - ln A)  (logarithmic mean).
w is the Kubo-Mori variance of the normal-ordered pair operator in the mean-field (Gaussian) state with the same gamma_1;
the quadratic term is the leading-order relative entropy between the state and that Gaussian state.  No fitted number.
kappa = grad S~ by automatic differentiation; the eigendecomposition of gamma_1 uses a custom backward pass that drops the
1/(n_i - n_j) terms inside degenerate blocks (exact here: S~ is invariant under rotations within such a block).
usage: tools/casimir_closure_pt2.py [T=200] [kick=0.3] [start: model|gibbs]"""
import sys
_T = float(sys.argv[1]) if len(sys.argv) > 1 else 200.0; KICK = float(sys.argv[2]) if len(sys.argv) > 2 else 0.3; START = sys.argv[3] if len(sys.argv) > 3 else "model"
sys.argv = ["x", str(_T), "exactG"]; exec(open("tools/casimir_closure.py").read().split("ad = lambda K, X")[0]); TT = _T
ad = lambda K, X: -1j * (K @ X - X @ K); R64 = torch.float64
def lin_map(G4): return torch.einsum("ijab,bak->ijk", tr_(np.einsum("pa,ijpq,qb->ijab", Ue, G4, Ue, optimize=True)).to(Cx), Bt.reshape(n, n, r))
L1 = lin_map(gram_sector([A_[p] for p in range(M)]))                                     # gamma_1[p,q] = <a_p^dag a_q>
L2f = lin_map(gram_sector([A_[q] @ A_[p] for p in range(M) for q in range(M)])).reshape(M, M, M, M, r)   # <a_p^dag a_q^dag a_s a_r>, all ordered pairs
cone_t = {k_: tr_(np.einsum("pa,ijpq,qb->ijab", Ue, v_, Ue, optimize=True)).to(Cx) for k_, v_ in cone.items()}
class EighDeg(torch.autograd.Function):                 # Hermitian eigendecomposition; backward masks degenerate pairs
    @staticmethod
    def forward(ctx, A): w, U = torch.linalg.eigh(A); ctx.save_for_backward(w, U); return w, U
    @staticmethod
    def backward(ctx, gw, gU):
        w, U = ctx.saved_tensors; Uh = U.conj().transpose(-1, -2); d = w[..., None, :] - w[..., :, None]
        F = torch.where(d.abs() > 1e-8, 1 / torch.where(d.abs() > 1e-8, d, torch.ones_like(d)), torch.zeros_like(d))
        inner = torch.zeros_like(U) if gU is None else F * (Uh @ gU)
        if gw is not None: inner = inner + torch.diag_embed(gw).to(U.dtype)
        gA = U @ inner @ Uh; return 0.5 * (gA + gA.conj().transpose(-1, -2))
def Sparts(V):                                         # V: (batch, r) real -> (S_1, correlation term) per batch element
    Vc = V.to(Cx); g1 = torch.einsum("pqk,bk->bpq", L1, Vc); g2 = torch.einsum("pqrsk,bk->bpqrs", L2f, Vc)
    lam = g2 - (torch.einsum("bpr,bqs->bpqrs", g1, g1) - torch.einsum("bps,bqr->bpqrs", g1, g1))
    w, U = EighDeg.apply(0.5 * (g1 + g1.conj().transpose(1, 2))); w = w.clamp(1e-12, 1 - 1e-12); wb = 1 - w
    lp = torch.einsum("bpk,bql,bpqrs,brm,bsn->bklmn", U.conj(), U.conj(), lam, U, U)
    lnA = (torch.log(w)[:, :, None, None, None] + torch.log(w)[:, None, :, None, None] + torch.log(wb)[:, None, None, :, None] + torch.log(wb)[:, None, None, None, :])
    lnB = (torch.log(wb)[:, :, None, None, None] + torch.log(wb)[:, None, :, None, None] + torch.log(w)[:, None, None, :, None] + torch.log(w)[:, None, None, None, :])
    d = lnB - lnA; small = d.abs() < 1e-6; Lm = torch.exp(lnA) * torch.where(small, 1 + d / 2, torch.expm1(d) / torch.where(small, torch.ones_like(d), d))
    return -(w * torch.log(w) + wb * torch.log(wb)).sum(1), (lp.abs() ** 2 / Lm).sum((1, 2, 3, 4)) / 8
Sm = lambda v: (lambda p: float(p[0][0] - p[1][0]))(Sparts(v[None]))
Ir = torch.eye(r, dtype=R64, device=dev); FD = 1e-5
def kappa_fd(v, which=None):
    out = []
    for sgn in (1, -1):
        s1, s2 = Sparts(v[None] + sgn * FD * Ir); out.append(s1 - s2 if which is None else (s1, -s2)[which])
    return (out[0] - out[1]) / (2 * FD)
def kappa(v, which=None):
    x = v.detach().clone().requires_grad_(True); s1, s2 = Sparts(x[None]); f = (s1 - s2 if which is None else (s1, -s2)[which])[0]
    return torch.autograd.grad(f, x)[0]
# checks: determinant, orbital-rotation invariance
rng = np.random.default_rng(1); B1e = to_e(gram_sector([A_[p] for p in range(M)])); hh = (B1e @ rng.standard_normal(B1e.shape[1])).reshape(n, n); Ur = tn(sla.expm(1j * 0.3 * (hh + hh.T)))
rot = lambda v, U: coords(U @ (Bt @ v.to(Cx)).reshape(n, n) @ U.conj().T)
v0r = rot(v0, Ur); print("rotation invariance at exact Gibbs: S_1 %.3e, correlation term %.3e (value %.5f, S_1 %.5f)" % (
    float((Sparts(v0r[None])[0] - Sparts(v0[None])[0]).abs()), float((Sparts(v0r[None])[1] - Sparts(v0[None])[1]).abs()), float(Sparts(v0[None])[1]), float(Sparts(v0[None])[0])))
w0 = torch.linalg.eigvalsh((L1 @ v0.to(Cx))).cpu().numpy(); print("natural occupations at exact Gibbs:", np.round(w0, 4))
vkk = rot(v0, tn(sla.expm(-0.3j * mu_e))); 
for nm_, vv_ in (("exact Gibbs", v0), ("kicked Gibbs", vkk)):
    ka, kf = kappa(vv_), kappa_fd(vv_); print("gradient check at %s: |autograd - finite difference| / |grad| = %.1e" % (nm_, float((ka - kf).norm() / kf.norm())))
idv = coords(tn(np.eye(n))); proj = lambda x: x - idv * (idv @ x) / (idv @ idv)
k_full = kappa(v0); k_mf = kappa(v0, 0); nb = float(torch.linalg.norm(proj(kap0)))
print("at exact Gibbs: |grad S~ - beta H| / |beta H| (trace-free) = %.3f  (mean-field entropy alone: %.3f); exact entropy %.5f, S~ %.5f, S_1 %.5f" % (
    float(torch.linalg.norm(proj(k_full - kap0))) / nb, float(torch.linalg.norm(proj(k_mf - kap0))) / nb, float(-(p0 * np.log(p0)).sum()), Sm(v0), float(Sparts(v0[None])[0])), flush=True)
info = {}
def closure(v):
    K = (Bt @ kappa(v).to(Cx)).reshape(n, n); sv = (Bt @ v.to(Cx)).reshape(n, n); rr = coords(ad(K, sv))
    Mk = torch.real(Bh @ (-1j * (torch.einsum("ab,bcj->acj", K, C3t) - torch.einsum("abj,bc->acj", C3t, K))).reshape(n * n, m))
    MM = Mk @ Mk.T; sh = 1e-10 * torch.trace(MM) / r
    y = -Mk.T @ torch.cholesky_solve(rr[:, None], torch.linalg.cholesky(MM + sh * Ir))[:, 0]
    info.update(res=float(torch.linalg.norm(Mk @ y + rr)), r=float(torch.linalg.norm(rr)), y=float(torch.linalg.norm(y)))
    return sv + torch.einsum("abj,j->ab", C3t, y.to(Cx))
rate = lambda v: coords(ad(Ht, closure(v)))
def hess(v): Hm = torch.stack([(kappa(v + 1e-4 * e) - kappa(v - 1e-4 * e)) / 2e-4 for e in Ir], 1); return 0.5 * (Hm + Hm.T)
Pm = Ir - torch.outer(idv, idv) / (idv @ idv); ve = v0.clone()
for it in range(40):
    gr = proj(kappa(ve) - kap0); Hm = hess(ve); step = -torch.linalg.lstsq(Pm @ Hm @ Pm - torch.outer(idv, idv), gr[:, None]).solution[:, 0]; ve = ve + proj(step)
    if float(step.norm()) < 1e-9: break
ev_h = torch.linalg.eigvalsh(Pm @ Hm @ Pm); ev_h = ev_h[ev_h.abs() > 1e-7]
def mins(v): sig = (Bt @ v.to(Cx)).reshape(n, n); return [float(torch.linalg.eigvalsh(torch.einsum("ijab,ba->ij", cone_t[c], sig)).min()) for c in "DQG"]
print("model thermal state: Newton %d steps, |grad| %.1e; |v_eq - v_Gibbs| = %.4f (|v_Gibbs - maximally mixed| = %.4f); Hessian of S~: max eig %.3e (concave if < 0), min %.3e" % (
    it + 1, float(proj(kappa(ve) - kap0).norm()), float((ve - v0).norm()), float(proj(v0).norm()), float(ev_h.max()), float(ev_h.min())))
print("model thermal state: min eig D/Q/G %.2e %.2e %.2e (exact Gibbs %.2e %.2e %.2e); E_eq - E_Gibbs = %.4f Ha; occupations %s" % (*mins(ve), *mins(v0), float(hv @ (ve - v0)), np.round(torch.linalg.eigvalsh(L1 @ ve.to(Cx)).cpu().numpy(), 4)), flush=True)
for nm, vv in (("exact Gibbs", v0), ("model thermal state", ve)):
    s_ = closure(vv); print("  %s: static rate |dv/dt| = %.2e; Casimir residual %.1e of |r| %.1e" % (nm, float(torch.linalg.norm(coords(ad(Ht, s_)))), info["res"], info["r"]))
eps = 1e-4; J = torch.stack([(rate(ve + eps * e) - rate(ve - eps * e)) / (2 * eps) for e in Ir], 1)
ev = torch.linalg.eigvals(J).cpu().numpy(); print("linearised generator at the model thermal state: max Re eig %.2e, growing modes (Re > 1e-4) %d of %d" % (ev.real.max(), (ev.real > 1e-4).sum(), r), flush=True)
if TT <= 0: sys.exit()
Uk = sla.expm(-1j * KICK * mu_e); rho_k = Uk @ np.diag(p0) @ Uk.conj().T; vk = rot(v0 if START == "gibbs" else ve, tn(Uk))
ts = np.arange(0, TT + 1e-9, 0.1); ph = np.exp(-1j * np.outer(ts, es)); ex_mu = np.array([np.real(np.sum((p[:, None] * rho_k * p.conj()[None, :]) * mu_e.T)) for p in ph])
ex_min = np.min([mins(coords(tn(p[:, None] * rho_k * p.conj()[None, :]))) for p in ph[::5]], 0)
v = vk.clone(); dt = 0.02; nst = int(round(TT / dt)); mu = [float(muv @ v)]; E0 = float(hv @ v); S0 = Sm(v); mn = np.array(mins(v)); dE = dS = mres = my = dmax = 0.0; t0 = time.time(); mtr = [mins(v)]
print("start: kick %.2f on %s; |v(0) - v_eq| = %.4f; E0 = %.6f, S~0 = %.6f; reference: exact dynamics from the kicked exact Gibbs state, min eig D/Q/G over run %.2e %.2e %.2e" % (KICK, START, float((v - ve).norm()), E0, S0, *ex_min), flush=True)
for i in range(1, nst + 1):
    k1 = rate(v); k2 = rate(v + 0.5 * dt * k1); k3 = rate(v + 0.5 * dt * k2); k4 = rate(v + dt * k3); v = v + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    if not torch.isfinite(v).all(): print("DIVERGED at t = %.2f" % (i * dt)); break
    if i % 5 == 0: mu.append(float(muv @ v))
    if i % 25 == 0:
        mtr.append(mins(v))
        dE = max(dE, abs(float(hv @ v) - E0)); dS = max(dS, abs(Sm(v) - S0)); mn = np.minimum(mn, mins(v)); mres = max(mres, info["res"] / max(info["r"], 1e-300)); my = max(my, info["y"]); dmax = max(dmax, float((v - ve).norm()))
    if i % 1250 == 0: print("  t = %5.0f: max|E-E0| %.1e  max|S~-S~0| %.1e  min eig D/Q/G %.2e %.2e %.2e  Casimir rel. residual %.1e  max|y| %.3f  max|v-v_eq| %.4f  (%.0fs)" % (i * dt, dE, dS, *mn, mres, my, dmax, time.time() - t0), flush=True)
mu = np.array(mu); k_ = min(len(mu), len(ex_mu)); err = mu[:k_] - ex_mu[:k_]; win = lambda a, b: np.sqrt(np.mean(err[(ts[:k_] >= a) & (ts[:k_] <= b)] ** 2)) if ts[k_ - 1] >= b - 1e-9 else float("nan")
def spectrum(t, x): w = np.hanning(len(x)); return np.abs(np.fft.rfft((x - x.mean()) * w, 8 * len(x))) * 2 / w.sum(), 2 * np.pi * np.fft.rfftfreq(8 * len(x), t[1] - t[0])
a1, om = spectrum(ts[:k_], mu[:k_]); a0, _ = spectrum(ts[:k_], ex_mu[:k_]); kk = (om > 0.1) & (om < 1.5)
print("dipole rms error 0-5 %.5f | 0-25 %.5f | 25-50 %.5f | 50-100 %.5f | 100-200 %.5f ; exact signal rms %.4f; spectrum cosine (full window) %.3f" % (win(0, 5), win(0, 25), win(25, 50), win(50, 100), win(100, 200), np.sqrt(np.mean((ex_mu - ex_mu.mean()) ** 2)), a1[kk] @ a0[kk] / np.linalg.norm(a1[kk]) / np.linalg.norm(a0[kk])))
np.savez("results/casimir_closure_pt2_%s_k%.2f%s.npz" % (START, KICK, "" if TT == 200 else "_T%d" % TT), t=ts[:k_], mu=mu[:k_], exact=ex_mu[:k_], mins=np.array(mtr), ex_mins=np.array([mins(coords(tn(p[:, None] * rho_k * p.conj()[None, :]))) for p in ph[::5]]))
