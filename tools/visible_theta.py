#!/usr/bin/env python3
r"""Numerical reversibility of the (X, Phi) flows: from the kicked (0.3) exact state propagate 10 a.u., apply
Theta: (X, Phi_j) -> (X*, (-1)^(j+1) Phi_j*), propagate 10 a.u., apply Theta, compare with the start.
Reported: |X_back - X_0|/|X_0|, |phi_back - phi_0|/|phi_0|, smallest cone eigenvalue at t = 10, at two RK4 steps
(an RK4 truncation error falls 16x per halving; a parity defect or a stiffness sensitivity does not).
usage: VIS_LEVELS=L [VIS_THETA_ONLY='state|variant;..'] tools/visible_theta.py [dt1 dt2]  >> results/visible_theta_H4_L{L}.log (the report parses the log)"""
import sys, json
exec(open("tools/visible_flow.py").read().split("\n# ==== END LIBRARY")[0])
dts = [float(a) for a in sys.argv[1:]] or [0.004, 0.002]
Uk = sla.expm(-1j * 0.3 * Mu); out = {}
variants = {"(X,Phi)+T": (make_rate_graph(True, True), True), "(X,Phi)": (make_rate_graph(False, True), True)}
if LEVELS == 1: variants.update({"F0+delta_H+T": (make_rate_graph(True, False), False), "F0+P": (f0P_rate, False)})
ONLY = [a for a in os.environ.get("VIS_THETA_ONLY", "").split(";") if a]       # optional "state|variant" list (resume / subset)
for sname in ("ground", "Gibbs"):
    rho = state_rho(sname); G = rdms(Uk @ rho @ Uk.conj().T, (2, 3))
    for name, (f, has_phi) in variants.items():
        if ONLY and "%s|%s" % (sname, name) not in ONLY: continue
        for dt in dts:
            y0 = (G[2], exact_phi(G)[0] if has_phi else torch.zeros(n2v * LEVELS, dtype=torch.float64, device=dev)); y = y0; n = int(round(10.0 / dt)); t0 = time.time()
            for _ in range(n): y = rk4(f, y, dt)
            fmin = min(cone_mins(y[0])); y = theta(y)
            for _ in range(n): y = rk4(f, y, dt)
            y = theta(y); ex = nrm(y[0] - y0[0]) / nrm(y0[0]); ep = nrm(y[1] - y0[1]) / max(nrm(y0[1]), 1e-300) if has_phi else 0.0
            print("%-7s %-14s dt=%.4f  |X_back-X_0|/|X_0| %.2e   |phi_back-phi_0|/|phi_0| %.2e   min cone eig at t=10: %+.2e   (%.0fs)" % (sname, name, dt, ex, ep, fmin, time.time() - t0), flush=True)
            out["%s|%s|%g" % (sname, name, dt)] = [ex, ep, fmin]
