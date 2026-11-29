#!/usr/bin/env python3
"""Energy and momentum history of the TR multiplier from the kicked (0.3) pure ground state, 50 a.u., RK4 dt = 0.01.
Tests the hypothesis that the 0.94 Ha drift is p left constant after a barrier impulse (no restoring force in the
cone interior), i.e. E(t) rises roughly linearly while |p| is flat and the barrier is inactive.
usage: tools/tr_multiplier_energy.py"""
src = open("tools/tr_multiplier.py").read().split("\n# ---------------- (1) sum rules")[0]
exec(src)
Uk = sla.expm(-1j * 0.3 * Mu)
G2 = rdms(Uk @ states["ground (pure)"] @ Uk.conj().T, (2,))[2]
f, ini = variants["TR"]; y = ini(G2); E0 = E_of(y[0]); dt = 0.01
print("   t     E-E0      |p|     min eig D/Q/G          |force|")
for k in range(5001):
    if k % 250 == 0:
        g1 = th.g1_of(y[0]); fp, mins = cone_force(g1, y[0])
        print("%5.1f  %+.4f  %.4f  %+.1e %+.1e %+.1e  %.2e" % (k * dt, E_of(y[0]) - E0, nrm(y[1]), *mins, nrm(fp)), flush=True)
    if k < 5000: y = rk4(f, y, dt)
