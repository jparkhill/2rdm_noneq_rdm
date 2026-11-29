#!/usr/bin/env python3
r"""Kicked propagation (wavefunction kick exp(-i 0.3 mu_x) on the FCI state, RDMs afterwards; no bath) of one flow.
usage: [VIS_LEVELS=L] tools/visible_propagate.py STATE VARIANT [T=200] [dt=0.01] [kick=0.3]
  STATE   ground | Gibbs                (FCI ground state; FCI Gibbs state kT = 0.5)
  VARIANT exact    rho(t) = e^{-iHt} rho e^{iHt} on the 70-dim sector
          F0P      rank 2, lambda_3 = 0, min-norm contraction correction (the F0+P of docs/SUMRULES.md)
          rank3    rank 3, lambda_4 = 0 (tools/rank3_flow.py rate_herm in a CUDA graph + symmetry projection)
          vis      (X, Phi) + tangent flow, L levels     [the new EOM]
          visnoT   (X, Phi), no positivity term          [ablation]
          f0HT     F0 + delta_H + tangent flow, no Phi   [ablation]
          f0H      F0 + delta_H                          [ablation: energy row only]
Output results/visible_prop_STATE_VARIANT[_L].npz: t_s, mu (every 0.1 a.u.); t_d and per-diagnostic arrays (every 0.5 a.u.):
  tr1 = Tr gamma_1 - N, tr2 = sum_pv gamma_2[p,v,p,v] - N(N-1), mins = smallest eigenvalue of D, Q, G, E = energy,
  nphi = |phi|, herm = |gamma_2 - gamma_2^dag|."""
import sys
exec(open("tools/visible_flow.py").read().split("\n# ==== END LIBRARY")[0])
state, variant = sys.argv[1], sys.argv[2]
Tend = float(sys.argv[3]) if len(sys.argv) > 3 else 200.0; dt = float(sys.argv[4]) if len(sys.argv) > 4 else 0.01
kick = float(sys.argv[5]) if len(sys.argv) > 5 else 0.3
tag = "%s_%s%s" % (state, variant, "_L%d" % LEVELS if variant in ("vis", "visnoT") else "") + ("_hid" if HIDDEN_ON else "") + ("" if kick == 0.3 else "_k%g" % kick) + (os.environ.get("VIS_TAG", ""))
Uk = sla.expm(-1j * kick * Mu); rho0 = state_rho(state); rho0 = Uk @ rho0 @ Uk.conj().T
ns = int(round(Tend / dt)); n_s = int(round(0.1 / dt)); n_d = int(round(0.5 / dt))
def diag2(g2):
    g1 = th.g1_of(g2)
    return (float(torch.einsum("pp->", g1).real) - N, float(torch.einsum("pvpv->", g2).real) - N * (N - 1), cone_mins(g2), E_of(g2),
            nrm(g2 - g2.permute(2, 3, 0, 1).conj()))
rec = {k: [] for k in ("t_s", "mu", "t_d", "tr1", "tr2", "mins", "E", "herm", "nphi")}
def sample(k, g2, nphi=0.0):
    if k % n_s == 0: rec["t_s"].append(k * dt); rec["mu"].append(float(torch.einsum("pq,pq->", mu1t, th.g1_of(g2)).real))
    if k % n_d == 0:
        a, b, m, E, hm_ = diag2(g2); rec["t_d"].append(k * dt); rec["tr1"].append(a); rec["tr2"].append(b); rec["mins"].append(m); rec["E"].append(E); rec["herm"].append(hm_); rec["nphi"].append(nphi)
t0 = time.time(); status = "ok"
print("=== %s | %s | T=%.0f dt=%.3g kick=%.2f levels=%d eps=%.0e sweeps=%d" % (state, variant, Tend, dt, kick, LEVELS, EPS_T, NSWEEP), flush=True)
if variant == "exact":
    U1 = sla.expm(-1j * dt * n_s * Hs); r = rho0.copy()
    for k in range(0, ns + 1, n_s):
        if k % n_s == 0 or k % n_d == 0: sample(k, rdms(r, (2,))[2])
        r = U1 @ r @ U1.conj().T
elif variant == "rank3":
    rate = F3.graphed("rate_herm"); g3 = rdms(rho0, (3,))[3]
    for k in range(ns + 1):
        if k % n_s == 0 or k % n_d == 0:
            g2 = torch.einsum("pvsqws->pvqw", g3) / (N - 2); sample(k, g2, abs(float(torch.einsum("pvxpvx->", g3).real) - N * (N - 1) * (N - 2)))
            if not np.isfinite(rec["mu"][-1]) or nrm(g3) > 50: status = "DIVERGED at t=%.2f" % (k * dt); break
        if k < ns:
            k1 = rate(g3); k2 = rate(g3 + 0.5 * dt * k1); k3 = rate(g3 + 0.5 * dt * k2); k4 = rate(g3 + dt * k3)
            g3 = sym_project(g3 + (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4))
else:
    f = f0P_rate if variant == "F0P" else make_rate_graph(*{"vis": (True, True), "visnoT": (False, True), "f0HT": (True, False), "f0H": (False, False)}[variant])
    G = rdms(rho0, (2, 3)); phi = exact_phi(G)[0]
    y = (G[2], phi if variant in ("vis", "visnoT") else 0 * phi); n0 = nrm(G[2])
    for k in range(ns + 1):
        if k % n_s == 0 or k % n_d == 0:
            sample(k, y[0], nrm(y[1]))
            if not np.isfinite(rec["mu"][-1]) or not nrm(y[0]) < 10 * n0: status = "DIVERGED at t=%.2f" % (k * dt); break
            if k % (20 * n_d) == 0: print("  t=%6.1f mu=%+.4f mins %+.2e %+.2e %+.2e  dE=%+.2e |phi|=%.4f  (%.0fs)" % (k * dt, rec["mu"][-1], *rec["mins"][-1], rec["E"][-1] - rec["E"][0], nrm(y[1]), time.time() - t0), flush=True)
        if k < ns:
            y = rk4(f, y, dt); y = (0.5 * (y[0] + y[0].permute(2, 3, 0, 1).conj()), y[1])
el = time.time() - t0
print("status %s ; %.0f s wall ; %.4f s per rate evaluation (incl. diagnostics)" % (status, el, el / max(1, 4 * ns)), flush=True)
print("tangent term: %d calls, active in %d, max |T| %.3e" % (TSTAT["calls"], TSTAT["active"], TSTAT["maxT"]))
np.savez("results/visible_prop_%s.npz" % tag, **{k: np.array(v) for k, v in rec.items()}, status=status, dt=dt, wall=el, levels=LEVELS,
         t_calls=TSTAT["calls"], t_active=TSTAT["active"], t_max=TSTAT["maxT"], eps=EPS_T, nsweep=NSWEEP)
