#!/usr/bin/env python3
"""Step-size dependence of the reversibility error of the TR multiplier (tools/tr_multiplier.py, test 3).
If the 5.8e-3 at dt = 0.002 is RK4 error at the kinked one-sided barrier, it must fall as dt is reduced.
usage: tools/tr_multiplier_revdt.py"""
src = open("tools/tr_multiplier.py").read().split("\n# ---------------- (1) sum rules")[0]
exec(src)
Uk = sla.expm(-1j * 0.3 * Mu)
rho = states["ground (pure)"]; G2 = rdms(Uk @ rho @ Uk.conj().T, (2,))[2]
theta = lambda y: (y[0].conj(), -y[1].conj())
f, ini = variants["TR"]
for dt in (0.004, 0.002, 0.001):
    n = int(round(10.0 / dt)); y0 = ini(G2); y = y0
    for _ in range(n): y = rk4(f, y, dt)
    y = theta(y)
    for _ in range(n): y = rk4(f, y, dt)
    y = theta(y)
    print("TR  dt %.3f  |X_back - X_0|/|X_0| %.2e" % (dt, nrm(y[0] - y0[0]) / nrm(y0[0])), flush=True)
