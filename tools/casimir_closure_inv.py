"""Casimir-projected rank-2 closure with an orbital-rotation-invariant model entropy.  H4, N = 4 sector, kT = 0.5.

Same construction as tools/casimir_closure.py (read its header), with the model entropy
    S~(gamma) = S_1(gamma_1) - (a/2) |lambda_2|^2,
    S_1 = -Tr[gamma_1 ln gamma_1 + (1 - gamma_1) ln(1 - gamma_1)],   lambda_2 = gamma_2 - gamma_1 ^ gamma_1 (pair matrix, p<q, r<s),
which is invariant under one-body unitaries (required: the 64 one-body Casimir conditions contain no rank-3 content and
cannot be fixed by the inner solve) and additive over non-interacting fragments.  a is one number, fitted so that
grad S~ is closest to beta H at the exact Gibbs state.  kappa = grad S~ by automatic differentiation.
usage: tools/casimir_closure_inv.py [T=200] [start: gibbs|model]"""
import sys
_T = float(sys.argv[1]) if len(sys.argv) > 1 else 200.0; START = sys.argv[2] if len(sys.argv) > 2 else "gibbs"
sys.argv = ["x", str(_T), "exactG"]; exec(open("tools/casimir_closure.py").read().split("ad = lambda K, X")[0]); TT = _T
ad = lambda K, X: -1j * (K @ X - X @ K)
G1 = gram_sector([A_[p] for p in range(M)]); g1_t = tr_(np.einsum("pa,ijpq,qb->ijab", Ue, G1, Ue, optimize=True)).to(Cx)
cone_t = {k_: tr_(np.einsum("pa,ijpq,qb->ijab", Ue, v_, Ue, optimize=True)).to(Cx) for k_, v_ in cone.items()}
L1 = torch.einsum("ijab,bak->ijk", g1_t, Bt.reshape(n, n, r)); L2 = torch.einsum("ijab,bak->ijk", cone_t["D"], Bt.reshape(n, n, r))    # gamma_1, D linear in v
pi_ = torch.as_tensor([p for p, q in pairs], device=dev); qi_ = torch.as_tensor([q for p, q in pairs], device=dev)
def wedge(g1, s, tp):
    g = g1.T if tp else g1; return s * (g[pi_][:, pi_] * g[qi_][:, qi_] - g[pi_][:, qi_] * g[qi_][:, pi_])
best = None                                            # fix the index convention on Slater determinants (lambda_2 must vanish)
rng = np.random.default_rng(1); X1 = rng.standard_normal((n * n, )) ; B1e = to_e(G1); hh = (B1e @ rng.standard_normal(B1e.shape[1])).reshape(n, n); Ur = sla.expm(1j * 0.3 * (hh + hh.T))
dstate = np.zeros((n, n), complex); dstate[3, 3] = 1.0; dstate = Ur @ (Ue.T @ dstate @ Ue) @ Ur.conj().T
vd = coords(tn(dstate))
for s in (1, -1):
    for tp in (0, 1):
        e = float(torch.linalg.norm(L2 @ vd.to(Cx) - wedge(L1 @ vd.to(Cx), s, tp)))
        if best is None or e < best[0]: best = (e, s, tp)
print("wedge convention: sign %+d, transpose %d; |lambda_2| of a rotated determinant = %.1e" % (best[1], best[2], best[0])); assert best[0] < 1e-10
def parts(v):
    g1 = L1 @ v.to(Cx); lam = L2 @ v.to(Cx) - wedge(g1, best[1], best[2]); w = torch.linalg.eigvalsh(0.5 * (g1 + g1.conj().T))
    return -(w * torch.log(w) + (1 - w) * torch.log(1 - w)).sum(), 0.5 * (lam.abs() ** 2).sum()
def grads(v):
    v = v.clone().requires_grad_(True); s1, l2 = parts(v); return torch.autograd.grad(s1, v, retain_graph=True)[0], torch.autograd.grad(l2, v)[0]
idv = coords(tn(np.eye(n))); proj = lambda x: x - idv * (idv @ x) / (idv @ idv)        # remove the identity (trace) direction
ga, gb = grads(v0); tgt = proj(kap0 - ga); a_fit = float(-(proj(gb) @ tgt) / (proj(gb) @ proj(gb)))
print("fit at exact Gibbs: a = %.4f; |grad S~ - beta H| / |beta H| (trace-free) = %.3f  (mean-field entropy alone: %.3f)" % (a_fit, float(torch.linalg.norm(tgt + a_fit * proj(gb)) / torch.linalg.norm(proj(kap0))), float(torch.linalg.norm(tgt) / torch.linalg.norm(proj(kap0)))))
Sm = lambda v: (lambda p: p[0] - a_fit * p[1])(parts(v))
def kappa(v): g = grads(v); return g[0] - a_fit * g[1]
info = {}
def closure(v):
    K = (Bt @ kappa(v).to(Cx)).reshape(n, n); sv = (Bt @ v.to(Cx)).reshape(n, n); rr = coords(ad(K, sv))
    Mk = torch.real(Bh @ (-1j * (torch.einsum("ab,bcj->acj", K, C3t) - torch.einsum("abj,bc->acj", C3t, K))).reshape(n * n, m))
    MM = Mk @ Mk.T; sh = 1e-10 * torch.trace(MM) / r
    y = -Mk.T @ torch.cholesky_solve(rr[:, None], torch.linalg.cholesky(MM + sh * torch.eye(r, dtype=torch.float64, device=dev)))[:, 0]
    info.update(res=float(torch.linalg.norm(Mk @ y + rr)), r=float(torch.linalg.norm(rr)), y=float(torch.linalg.norm(y)))
    return sv + torch.einsum("abj,j->ab", C3t, y.to(Cx))
rate = lambda v: coords(ad(Ht, closure(v)))
# model thermal state: maximise S~ - beta E on the trace-one plane (Newton)
Hs_ = lambda v: torch.autograd.functional.hessian(lambda x: Sm(x), v)
ve = v0.clone()
for it in range(30):
    gr = proj(kappa(ve) - kap0); Hm = Hs_(ve); Hm = 0.5 * (Hm + Hm.T)
    Pm = torch.eye(r, dtype=torch.float64, device=dev) - torch.outer(idv, idv) / (idv @ idv); Hp = Pm @ Hm @ Pm - torch.outer(idv, idv)
    step = -torch.linalg.solve(Hp, gr); ve = ve + proj(step)
    if float(step.norm()) < 1e-12: break
ev_h = torch.linalg.eigvalsh(Pm @ Hm @ Pm); ev_h = ev_h[ev_h.abs() > 1e-9]
print("model thermal state: Newton %d steps, |grad| %.1e; |v_eq - v_Gibbs| = %.4f (|v_Gibbs - maximally mixed| = %.4f); Hessian of S~ there: max eig %.3e (concave if < 0), min %.3e" % (
    it + 1, float(proj(kappa(ve) - kap0).norm()), float((ve - v0).norm()), float(proj(v0).norm()), float(ev_h.max()), float(ev_h.min())), flush=True)
def mins(v): sig = (Bt @ v.to(Cx)).reshape(n, n); return [float(torch.linalg.eigvalsh(torch.einsum("ijab,ba->ij", cone_t[c], sig)).min()) for c in "DQG"]
print("model thermal state: min eig D/Q/G %.2e %.2e %.2e (exact Gibbs %.2e %.2e %.2e); E_eq - E_Gibbs = %.4f Ha" % (*mins(ve), *mins(v0), float(hv @ (ve - v0))))
for nm, vv in (("exact Gibbs", v0), ("model thermal state", ve)):
    s_ = closure(vv); print("  %s: static rate |dv/dt| = %.2e; Casimir residual %.1e of |r| %.1e" % (nm, float(torch.linalg.norm(coords(ad(Ht, s_)))), info["res"], info["r"]))
eps = 1e-5; J = torch.stack([(rate(ve + eps * e) - rate(ve - eps * e)) / (2 * eps) for e in torch.eye(r, dtype=torch.float64, device=dev)], 1)
ev = torch.linalg.eigvals(J).cpu().numpy(); print("linearised generator at the model thermal state: max Re eig %.2e, growing modes (Re > 1e-5) %d of %d" % (ev.real.max(), (ev.real > 1e-5).sum(), r), flush=True)
Ukt = tn(Uk); vstart = (v0 if START == "gibbs" else ve); vk = coords(Ukt @ (Bt @ vstart.to(Cx)).reshape(n, n) @ Ukt.conj().T)
ts = np.arange(0, TT + 1e-9, 0.1); ph = np.exp(-1j * np.outer(ts, es)); ex_mu = np.array([np.real(np.sum((p[:, None] * rho_k * p.conj()[None, :]) * mu_e.T)) for p in ph])
ex_min = np.min([mins(coords(tn(p[:, None] * rho_k * p.conj()[None, :]))) for p in ph[::5]], 0)
v = vk.clone(); dt = 0.02; nst = int(round(TT / dt)); mu = [float(muv @ v)]; E0 = float(hv @ v); S0 = float(Sm(v)); mn = np.array(mins(v)); dE = dS = mres = my = 0.0; t0 = time.time()
print("start: kicked %s; E0 = %.6f, S~0 = %.6f; reference = exact dynamics from the kicked exact Gibbs state, min eig D/Q/G over run %.2e %.2e %.2e" % (START, E0, S0, *ex_min), flush=True)
for i in range(1, nst + 1):
    k1 = rate(v); k2 = rate(v + 0.5 * dt * k1); k3 = rate(v + 0.5 * dt * k2); k4 = rate(v + dt * k3); v = v + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    if not torch.isfinite(v).all(): print("DIVERGED at t = %.2f" % (i * dt)); break
    if i % 5 == 0: mu.append(float(muv @ v))
    if i % 25 == 0:
        dE = max(dE, abs(float(hv @ v) - E0)); dS = max(dS, abs(float(Sm(v)) - S0)); mn = np.minimum(mn, mins(v)); mres = max(mres, info["res"] / max(info["r"], 1e-300)); my = max(my, info["y"])
    if i % 1250 == 0: print("  t = %5.0f: max|E-E0| %.1e  max|S~-S~0| %.1e  min eig D/Q/G %.2e %.2e %.2e  Casimir rel. residual %.1e  max|y| %.3f  |v-v_eq| %.4f  (%.0fs)" % (i * dt, dE, dS, *mn, mres, my, float(torch.linalg.norm(v - ve)), time.time() - t0), flush=True)
mu = np.array(mu); k_ = min(len(mu), len(ex_mu)); err = mu[:k_] - ex_mu[:k_]; win = lambda a, b: np.sqrt(np.mean(err[(ts[:k_] >= a) & (ts[:k_] <= b)] ** 2)) if ts[k_ - 1] >= b else float("nan")
def spectrum(t, x): w = np.hanning(len(x)); return np.abs(np.fft.rfft((x - x.mean()) * w, 8 * len(x))) * 2 / w.sum(), 2 * np.pi * np.fft.rfftfreq(8 * len(x), t[1] - t[0])
a1, om = spectrum(ts[:k_], mu[:k_]); a0, _ = spectrum(ts[:k_], ex_mu[:k_]); kk = (om > 0.1) & (om < 1.5)
print("dipole rms error 0-5 %.5f | 0-25 %.5f | 25-50 %.5f | 50-100 %.5f | 100-200 %.5f ; spectrum cosine (full window) %.3f" % (win(0, 5), win(0, 25), win(25, 50), win(50, 100), win(100, 200), a1[kk] @ a0[kk] / np.linalg.norm(a1[kk]) / np.linalg.norm(a0[kk])))
np.savez("results/casimir_closure_inv_%s.npz" % START, t=ts[:k_], mu=mu[:k_], exact=ex_mu[:k_])
