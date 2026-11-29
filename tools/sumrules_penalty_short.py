#!/usr/bin/env python3
"""Ground state, our rank-2 EOM (no bath): R_1..R_4 from a SHORT window (t <= 0.02 a.u., dt = 1e-4, degree 7),
because with the barrier on the high derivatives (R_5 ~ 4e3) contaminate the 0.4 a.u. fit of tools/sumrules_penalty.py.
usage: tools/sumrules_penalty_short.py"""
src = open("tools/sumrules_penalty.py").read().split("\nw = np.exp(")[0]
exec(src)
DT, TE, DEG = 1e-4, 0.02, 7; tg = np.arange(int(round(TE / DT)) + 1) * DT
rho = np.outer(Ue[:, 0], Ue[:, 0].conj()); rp, rm = Ukp @ rho @ Ukp.conj().T, Ukm @ rho @ Ukm.conj().T
Gp, Gm, G0 = rdms(rp, (2,)), rdms(rm, (2,)), rdms(rho, (2,))
Rx = exact_R(rho); print("exact            " + "  ".join("%+.5e" % x for x in Rx[:5]))
U1 = sla.expm(-1j * DT * Hs)
def ex_traj(r):
    out = []
    for _ in tg: out.append(np.trace(Mu @ r).real); r = U1 @ r @ U1.conj().T
    return np.array(out)
print("exact (fit)      " + "  ".join("%+.5e" % x for x in derivs((ex_traj(rp) - ex_traj(rm)) / (2 * KAP))[:5]))
for iname, ini in (("d0=0", lambda G, k: torch.zeros((base.nP, base.nP), dtype=C, device=dev)), ("slaved", lambda G, k: dhard(G[2]))):
    for b in ("on", "off"):
        f = mk_rate(thb[b]); R = derivs((traj(f, (Gp[2], ini(Gp, KAP)), mu_of2) - traj(f, (Gm[2], ini(Gm, -KAP)), mu_of2)) / (2 * KAP))
        print("%-6s barrier %-3s " % (iname, b) + "  ".join("%+.5e" % x for x in R[:5]) + "   | rel err R1 %.2e R3 %.2e" % (abs(R[1] - Rx[1]) / abs(Rx[1]), abs(R[3] - Rx[3]) / abs(Rx[3])), flush=True)
