#!/usr/bin/env python3
r"""Short-time sum rules of the (X, Phi) EOM, by the protocol of tools/sumrules.py (docs/SUMRULES.md sections 1, 3):
wavefunction kick exp(-/+ i kappa mu_x), kappa = 1e-3, on the exact FCI state; closures propagated from the exact
RDMs (and exact phi) of each kicked state; r(t) = [mu_+(t) - mu_-(t)]/(2 kappa); R_n = d^n r/dt^n(0) from a
polynomial fit.  Two fit protocols, applied identically to every variant:
   long : RK4 dt = 2e-3, window 0.4 a.u., degree 10     (docs/SUMRULES.md section 3)
   short: RK4 dt = 1e-4, window 0.02 a.u., degree 7     (docs/SUMRULES.md section 5, used there for the ground state)
Exact R_n = -i^{n+1} Tr(rho [ad_H^n mu, mu]) (commutators, no fit).
usage: VIS_LEVELS=L tools/visible_sumrules.py   -> results/visible_sumrules_H4_L{L}.{log,json}"""
import sys, json
exec(open("tools/visible_flow.py").read().split("\n# ==== END LIBRARY")[0])
variants = {"(X,Phi)+T L=%d" % LEVELS: (make_rate_graph(True, True), True), "(X,Phi) L=%d" % LEVELS: (make_rate_graph(False, True), True)}
if LEVELS == 1:
    variants.update({"F0+P": (f0P_rate, False), "F0+delta_H": (make_rate_graph(False, False), False), "F0+delta_H+T": (make_rate_graph(True, False), False)})
r3g = F3.graphed("rate_herm")
out = {}
for sname in ("Gibbs", "ground"):
    rho = state_rho(sname); rp, rm = Ukp @ rho @ Ukp.conj().T, Ukm @ rho @ Ukm.conj().T; Rx = exact_R(rho); out[sname] = {"exact": list(Rx)}
    Gp, Gm = rdms(rp, (2, 3)), rdms(rm, (2, 3))
    print("\n================ %s   exact R_1..R_5: %s" % (sname, "  ".join("%+.6e" % x for x in Rx[1:])), flush=True)
    for proto, (DT, TE, DEG) in (("long", (2e-3, 0.4, 10)), ("short", (1e-4, 0.02, 7))):
        tg = np.arange(int(round(TE / DT)) + 1) * DT
        U1 = sla.expm(-1j * DT * Hs)
        def ex_traj(r):
            o = []
            for _ in tg: o.append(np.trace(Mu @ r).real); r = U1 @ r @ U1.conj().T
            return np.array(o)
        Rfit = derivs((ex_traj(rp) - ex_traj(rm)) / (2 * KAP))
        def show(name, R):
            out[sname]["%s|%s" % (proto, name)] = list(R)
            print("  %-5s %-18s " % (proto, name) + "  ".join(("R%d %.2e" % (n, abs(R[n] - Rx[n]) / abs(Rx[n]))) if n % 2 else ("R%d [%+.1e]" % (n, R[n])) for n in range(1, 6)), flush=True)
        show("exact traj (fit)", Rfit)
        for name, (f, has_phi) in variants.items():
            ini = lambda G: (G[2], exact_phi(G)[0] if has_phi else torch.zeros(n2v * LEVELS, dtype=torch.float64, device=dev))
            show(name, derivs((traj(f, ini(Gp), mu_of2) - traj(f, ini(Gm), mu_of2)) / (2 * KAP)))
        if LEVELS == 1:
            show("rank 3", derivs((traj(lambda y: (r3g(y[0]),), (Gp[3],), mu_of3) - traj(lambda y: (r3g(y[0]),), (Gm[3],), mu_of3)) / (2 * KAP)))
            show("rank 3+P", derivs((traj(r3P, (Gp[3],), mu_of3) - traj(r3P, (Gm[3],), mu_of3)) / (2 * KAP)))
json.dump(out, open("results/visible_sumrules_H4_L%d.json" % LEVELS, "w"), indent=1)
print("\nodd n: relative error |R_n - R_n^exact|/|R_n^exact| ; even n: absolute R_n in brackets (exact 0)")
