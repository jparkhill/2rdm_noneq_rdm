#!/usr/bin/env python3
r"""Cost of one right-hand-side evaluation of the (X, Phi) EOM (reference implementation of tools/visible_flow.py)
against the closed rank-3 flow (tools/rank3_flow.py), on the local GPU, complex128.
  mode real  : H4, M = 8, the actual flows (CUDA graphs), best of 5 x 20 evaluations, at the kicked ground state
               (tangent term active) and the kicked Gibbs state (tangent term inactive).  VIS_LEVELS selects L.
  mode scale M.. : synthetic tensors (random h, V, random Hermitian antisymmetric gamma_3 as in rank3_flow.bench).
               Times the pieces of the Phi equation separately, best of 3:
                 rank3      F.rate_herm(gamma_3)                         the closed rank-3 rate (baseline)
                 core       sep_3 + Drift_3 + C_4[sep_4]                 the rank-3 EOM evaluated on sep_3 + lambda_3^vis
                 dsep       product-rule d sep_3/dt, d sep_2/dt
                 C3         C_3 applied to a 6-index tensor (8 Wick terms, each a 3-index contraction with V)
                 lift       (C_3 C_3^T)^+ as a dense C(M,2)^2 x C(M,2)^2 matvec (random matrix of that shape: timing
                            only) + C_3^T applied as 8 tensor contractions + projection on antisymmetric Hermitian
               F0 and delta_H (O(M^6), a few ms) are not included in the synthetic totals.
usage: tools/visible_bench.py real | scale 8 10 12 14 16    -> results/visible_bench_{real_L,scale}.json"""
import sys, json, os, time, itertools
mode = sys.argv[1]
def best(f, n=3, rep=1):
    import torch
    f(); torch.cuda.synchronize(); ts = []
    for _ in range(n):
        t0 = time.time()
        for _ in range(rep): f()
        torch.cuda.synchronize(); ts.append((time.time() - t0) / rep)
    return min(ts)
if mode == "real":
    exec(open("tools/visible_flow.py").read().split("\n# ==== END LIBRARY")[0])
    Uk = sla.expm(-1j * 0.3 * Mu); out = {"levels": LEVELS}
    r3g = F3.graphed("rate_herm")
    for sname in ("ground", "Gibbs"):
        G = rdms(Uk @ state_rho(sname) @ Uk.conj().T, (2, 3)); y = (G[2], exact_phi(G)[0])
        row = {"rank 3 (rate_herm, CUDA graph)": best(lambda: r3g(G[3]), 5, 20), "F0+P (eager)": best(lambda: f0P_rate(y), 5, 20)}
        for nm, a in (("F0+delta_H (graph)", (False, False)), ("F0+delta_H+T (graph)", (True, False)), ("(X,Phi) L=%d (graph)" % LEVELS, (False, True)), ("(X,Phi)+T L=%d (graph)" % LEVELS, (True, True))):
            f = make_rate_graph(*a); row[nm] = best(lambda: f(y), 5, 20)
        out[sname] = row
        print("kicked %s: " % sname + " ; ".join("%s %.4f s" % kv for kv in row.items()), flush=True)
    json.dump(out, open("results/visible_bench_real_L%d.json" % LEVELS, "w"), indent=1)
else:
    import numpy as np, torch
    sys.path.insert(0, "."); sys.path.insert(0, "tools")
    import rank3_flow as r3
    from rank3_flow import wick_compiled, Path, sym_project, C, dev
    torch.set_grad_enabled(False); rows = []
    for M in [int(a) for a in sys.argv[2:]]:
        N = 4 if M == 8 else M // 2; h, V, g3 = r3.random_inputs(M, N); F = r3.Rank3Flow(h, V, N)
        sh = {"V": (M,) * 4, ("G", 3): (M,) * 6}
        c3 = [(c, Path(e, [sh[k] for k in ks]), e) for c, e, ks in wick_compiled(2) if ("G", 3) in ks]
        def C3(x):
            tot = 0
            for c, P, e in c3: tot = tot + c * P(F.V, x)
            return tot
        def C3adj(Y):                                  # adjoint of C_3 on full tensors, projected on antisymmetric Hermitian
            tot = 0
            for c, P, e in c3:
                ins, o = e.split("->"); a, b = ins.split(","); tot = tot + np.conj(c) * torch.einsum("%s,%s->%s" % (a, o, b), F.V.conj(), Y)
            return sym_project(tot)
        g1, g2, tab = F.lower(g3); g1d, g2d = 0.3 * g1, 0.3 * g2
        def dsum(terms, dtab):
            tot = 0
            for sg, P, keys in terms:
                for i, k in enumerate(keys):
                    if k in dtab: ops = [tab[kk] for kk in keys]; ops[i] = dtab[k]; tot = tot + sg * P(*ops)
            return tot
        n2 = (M * (M - 1) // 2) ** 2; Gp = torch.randn((n2, n2), dtype=torch.float64, device=dev) / n2; yv = torch.randn(n2, dtype=torch.float64, device=dev)
        Y4 = g2
        if M == 8:    # adjoint check: <Y, C3 x> = <C3adj Y, x>
            a = torch.sum(Y4.conj() * C3(g3)).real; b = torch.sum(C3adj(Y4).conj() * g3).real; print("M=8 adjoint check: %.3e vs %.3e" % (float(a), float(b)))
        t = {"M": M,
             "rank3": best(lambda: F.rate_herm(g3)),
             "core": best(lambda: F.drift_core(F._sum(F.sep[3], tab) + tab[("L", 3)], hermitian=True) + F.collision_fact(tab, hermitian=True)),
             "dsep": best(lambda: dsum(F.sep[3], {("G", 1): g1d, ("L", 2): g2d}) + 0 * dsum(F.sep[2], {("G", 1): g1d}).sum()),
             "C3": best(lambda: C3(g3)),
             "lift": best(lambda: (Gp @ yv, C3adj(Y4)))}
        t["vis_total"] = t["core"] + t["dsep"] + t["C3"] + t["lift"]; rows.append(t)
        print("M=%2d  rank3 %.4f | (X,Phi) Phi-equation: core %.4f  dsep %.4f  C3 %.4f  lift %.4f  total %.4f s | ratio total/rank3 %.2f"
              % (M, t["rank3"], t["core"], t["dsep"], t["C3"], t["lift"], t["vis_total"], t["vis_total"] / t["rank3"]), flush=True)
        del F, Gp; torch.cuda.empty_cache()
    for a, b in zip(rows[:-1], rows[1:]):
        ex = lambda k: np.log(b[k] / a[k]) / np.log(b["M"] / a["M"])
        print("effective exponent M=%d->%d: rank3 %.2f, (X,Phi) total %.2f, core %.2f, C3 %.2f, lift %.2f" % (a["M"], b["M"], ex("rank3"), ex("vis_total"), ex("core"), ex("C3"), ex("lift")))
    json.dump(rows, open("results/visible_bench_scale.json", "w"), indent=1)
