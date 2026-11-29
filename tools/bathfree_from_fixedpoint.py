#!/usr/bin/env python3
"""Bath switched OFF, no kick: start each closure at its annealed weak-bath fixed point (eta=5e-4, kT=0.5) and
propagate the closed Hamiltonian flow.  Records energy E = h.g1 + V.g2/4, dipole, |g2(t)-g2(0)|/|g2(0)|, cone minima.
Exact dynamics from the exact reference rho conserves E exactly; its g2 moves only through coherences of rho in H's basis.
usage: bathfree_from_fixedpoint.py {rank2|rank3} T_END DT"""
import os, sys, time
mode, T_END, DT = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]); sys.argv = [sys.argv[0]]
os.environ["BATH_ETA"] = "5e-4"
import numpy as np, torch
sys.path.insert(0, "."); sys.path.insert(0, "tools")
nrm = np.linalg.norm; ns = int(round(T_END / DT)); no = int(round(0.5 / DT)); rec = []; t0 = time.time()
out = "results/bathfree_fixedpoint_%s_kT0.50" % mode
if mode == "rank2":
    sys.argv = [sys.argv[0], "tools"]; src = open("tools/thermal_pole_diag.py").read()
    exec(src.split("# ---------------- exact sticks")[0]); exec(src.split("# ---------------- closure Jacobian at its fixed point")[1].split("def Fext")[0].split("\n", 2)[2])
    E = lambda a, b: float(np.real(np.einsum("pq,pq", h, a) + 0.25 * np.einsum("pvqw,pvqw", V, b)))
    z = np.load("results/thermal_fixedpoints_annealed_kT0.50.npz"); y = z["y_0.0005"]; rho = z["rho_0.0005"]
    print("E Gibbs %.6f ; E exact reference %.6f" % (float(w @ es), np.real(np.trace(Hs @ rho))))
    re = Ue.conj().T @ rho @ Ue; off = re - np.diag(np.diag(re)); print("exact reference: |[H,rho]| %.2e, off-diagonal (energy basis) norm / norm %.3e" % (nrm(Hs @ rho - rho @ Hs), nrm(off) / nrm(re)))
    g2 = th.from_mat2(up(hm(y[:n2]))); delta = up(hm(y[n2:])); g20 = g2.cpu().numpy()
    a, b = th.rhs(g2, delta); print("bath on : |rate X| %.2e" % float(torch.linalg.norm(th.to_mat2(a))))
    br.ETA = 0.0; a, b = th.rhs(g2, delta); print("bath off: |rate X| %.2e |rate delta| %.2e" % (float(torch.linalg.norm(th.to_mat2(a))), float(torch.linalg.norm(b))), flush=True)
    f = lambda y_: th.rhs(*y_)
    for k in range(ns + 1):
        if k % no == 0:
            g2n = g2.cpu().numpy(); g1n = th.g1_of(g2).cpu().numpy(); D, Q, G = th.cones(th.g1_of(g2), g2)
            rec.append([k * DT, E(g1n, g2n), np.einsum("pq,pq", mu1, g1n).real, nrm(g2n - g20) / nrm(g20)] + [float(torch.linalg.eigvalsh(0.5 * (P + P.conj().T)).min()) for P in (D, Q, G)] + [float(torch.linalg.norm(delta))])
            if k % (20 * no) == 0: print("  t=%6.1f E %.6f mu %.5f |dg2| %.4f min D/Q/G %.2e %.2e %.2e |delta| %.4f (%.0fs)" % (*rec[-1], time.time() - t0), flush=True); np.save(out + ".npy", np.array(rec))
        if k < ns:
            k1 = f((g2, delta)); k2 = f((g2 + .5 * DT * k1[0], delta + .5 * DT * k1[1])); k3 = f((g2 + .5 * DT * k2[0], delta + .5 * DT * k2[1])); k4 = f((g2 + DT * k3[0], delta + DT * k3[1]))
            g2 = g2 + DT / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); delta = delta + DT / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            g2 = 0.5 * (g2 + g2.permute(2, 3, 0, 1).conj()); delta = 0.5 * (delta + delta.conj().T)
else:
    import rank3_bath as rb
    from rank3_bath import C, dev
    S, A1 = rb.setup(); M, N = S["M"], S["N"]; h, V = S["h"], S["V"]
    E = lambda a, b: float(np.real(np.einsum("pq,pq", h, a) + 0.25 * np.einsum("pvqw,pvqw", V, b)))
    CF = rb.ClosedBathFlow(S, A1); P = CF.P; T = lambda a: torch.as_tensor(a, dtype=C, device=dev)
    Y = T(P.hm(np.load("results/rank3_bath_fixedpoint_kT0.50_eta5e-4.npz")["x"])); mu1 = S["mu1"]
    rate = lambda Y_: (lambda r: 0.5 * (r + r.conj().T))(P.pack(CF.rate(P.unpack(Y_), bath=False)))
    print("bath on : |rate| %.2e ; bath off: |rate| %.2e" % (float(torch.linalg.norm(CF.rateY(Y))), float(torch.linalg.norm(rate(Y)))), flush=True)
    g20 = None
    for k in range(ns + 1):
        if k % no == 0:
            g3 = P.unpack(Y); g1n = CF.g1_of(g3).cpu().numpy(); g2n = (torch.einsum("pvsqws->pvqw", g3) / (N - 2)).cpu().numpy()
            if g20 is None: g20 = g2n
            rec.append([k * DT, E(g1n, g2n), np.einsum("pq,pq", mu1, g1n).real, nrm(g2n - g20) / nrm(g20), *rb.cone_mins(g1n, g2n, M), float(np.linalg.eigvalsh(Y.cpu().numpy()).min())])
            if k % (20 * no) == 0: print("  t=%6.1f E %.6f mu %.5f |dg2| %.4f min D/Q/G %.2e %.2e %.2e D3 %.2e (%.0fs)" % (*rec[-1], time.time() - t0), flush=True); np.save(out + ".npy", np.array(rec))
        if k < ns:
            k1 = rate(Y); k2 = rate(Y + .5 * DT * k1); k3 = rate(Y + .5 * DT * k2); k4 = rate(Y + DT * k3); Y = Y + DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4); Y = 0.5 * (Y + Y.conj().T)
np.save(out + ".npy", np.array(rec)); r = np.array(rec)
print("done: E drift over run: max |E(t)-E(0)| %.2e, E(end)-E(0) %+.2e ; max |dg2| %.4f ; dipole range [%.5f, %.5f]" % (np.abs(r[:, 1] - r[0, 1]).max(), r[-1, 1] - r[0, 1], r[:, 3].max(), r[:, 2].min(), r[:, 2].max()))
