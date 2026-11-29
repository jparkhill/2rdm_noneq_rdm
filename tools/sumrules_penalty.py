#!/usr/bin/env python3
"""Short-time sum rules of OUR rank-2 EOM (no bath), from exact states.

Equation (tools/thermalize.py Thermal.rhs with bath strength 0), state (X = 2 gamma_2, delta):
    dX/dt     = F0(X) + delta
    d delta/dt = ( -(delta - delta_hard(X)) - force_perp(X) ) / tau,      tau = 0.5
F0 = exact rank-2 EOM with lambda_3 = 0; delta_hard = min-norm pair matrix making Tr_2(F0 + delta_hard)/(N-1) equal
the exact gamma_1 EOM; force_perp = softplus barrier force on the D, Q, G eigenvalues (kappa_neg = 1e4, width
eps = 1e-3) with its contraction component removed.  Same kick, fit and states as tools/sumrules.py.
Initial delta (the EOM does not fix it):
  d0=0       delta(0) = 0 at both kicked states
  rot        delta(0) = U delta_hard(X_exact) U^dag  (slaved at the unkicked state, rotated with the kick, as in the runs)
  slaved     delta(0) = delta_hard(X_kappa)          (slaved at each kicked state)
Each with the barrier on (kappa_neg = 1e4) and off (kappa_neg = 0).  usage: tools/sumrules_penalty.py"""
import sys
src = open("tools/sumrules.py").read().split("w = np.exp(-(es - es[0])")[0]
exec(src)
thb = {"on": th, "off": Thermal(base, A1, 0.5, 0.5, 0.0, 1e-3)}
def mk_rate(t_):
    return lambda y: t_.rhs(y[0], y[1])
dhard = lambda g2: delta_hard(g2, th.F0(th.g1_of(g2), g2))
u_of = lambda k: T(sla.expm(-1j * k * mu1))
def rot(d, k):
    u = u_of(k); g = th.from_mat2(d)
    return th.to_mat2(torch.einsum("pa,vb,abcd,qc,wd->pvqw", u.conj(), u.conj(), g, u, u))
def cone_min(g2):
    D, Q, G = th.cones(th.g1_of(g2), g2); return [float(torch.linalg.eigvalsh(0.5 * (P + P.conj().T)).min()) for P in (D, Q, G)]
w = np.exp(-(es - es[0]) / 0.5); w /= w.sum()
states = {"ground (pure)": np.outer(Ue[:, 0], Ue[:, 0].conj()), "Gibbs kT=0.5 (mixed)": (Ue * w) @ Ue.conj().T}
res_all = {}
for sname, rho in states.items():
    print("\n================ %s" % sname, flush=True)
    rp, rm = Ukp @ rho @ Ukp.conj().T, Ukm @ rho @ Ukm.conj().T
    Gp, Gm, G0 = rdms(rp, (2,)), rdms(rm, (2,)), rdms(rho, (2,))
    print("exact min eig D/Q/G: %.2e %.2e %.2e ; |delta_hard(X_exact)| %.3e" % (*cone_min(G0[2]), nrm(dhard(G0[2]))))
    for b in ("on", "off"):
        a, d = thb[b].rhs(G0[2], dhard(G0[2])); print("barrier %-3s at exact state, delta slaved: |dX/dt| %.3e  |d delta/dt| %.3e" % (b, nrm(th.to_mat2(a)), nrm(d)))
    Rex = exact_R(rho); res = {"exact": Rex}
    print("%-22s R_n:  " % "exact" + "  ".join("%+.6e" % x for x in Rex))
    inits = {"d0=0": lambda G, k: torch.zeros((base.nP, base.nP), dtype=C, device=dev),
             "rot": lambda G, k: rot(dhard(G0[2]), k),
             "slaved": lambda G, k: dhard(G[2])}
    for iname, ini in inits.items():
        for b in ("on", "off"):
            name = "%s/barrier %s" % (iname, b); f = mk_rate(thb[b])
            r = (traj(f, (Gp[2], ini(Gp, KAP)), mu_of2) - traj(f, (Gm[2], ini(Gm, -KAP)), mu_of2)) / (2 * KAP)
            res[name] = derivs(r)
            print("%-22s R_n:  " % name + "  ".join("%+.6e" % x for x in res[name]), flush=True)
    if sname.startswith("ground"):                 # step-size check where the barrier is stiffest
        global DT, tg
        DT0, tg0 = DT, tg; DT = 1e-3; tg = np.arange(int(round(TE / DT)) + 1) * DT
        f = mk_rate(thb["on"]); r = (traj(f, (Gp[2], dhard(Gp[2])), mu_of2) - traj(f, (Gm[2], dhard(Gm[2])), mu_of2)) / (2 * KAP)
        print("%-22s R_n:  " % "slaved/on dt=1e-3" + "  ".join("%+.6e" % x for x in derivs(r)), flush=True)
        DT, tg = DT0, tg0
    res_all[sname] = res
np.save("results/sumrules_penalty_H4.npy", res_all, allow_pickle=True)
print("\nRelative errors for odd n; absolute R_n for even n (exact 0)")
for sname, res in res_all.items():
    print("== %s" % sname); Rx = res["exact"]
    for name, R in res.items():
        if name == "exact": continue
        print("  %-20s " % name + "  ".join(("n=%d %.2e" % (n, abs(R[n] - Rx[n]) / abs(Rx[n]))) if n % 2 else ("n=%d [%+.1e]" % (n, R[n])) for n in range(1, 6)))
