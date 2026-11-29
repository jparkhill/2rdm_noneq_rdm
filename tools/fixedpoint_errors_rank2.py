"""Rank-2 annealed fixed points vs the exact reference: energy, gamma_1, gamma_2 errors, occupations, cones.
Usage: tools/fixedpoint_errors_rank2.py tools"""
import os, sys
S = sys.argv[1]; sys.argv = [sys.argv[0], S]
src = open(S + "/thermal_pole_diag.py").read()
exec(src.split("# ---------------- peaks of the stored")[0].split("# ---------------- exact sticks")[0])
exec(src.split("# ---------------- closure Jacobian at its fixed point")[1].split("def Fext")[0].split("\n", 2)[2])
z = np.load("results/thermal_fixedpoints_annealed_kT0.50.npz")
E = lambda a, b: float(np.real(np.einsum("pq,pq", h, a) + 0.25 * np.einsum("pvqw,pvqw", V, b)))
nrm = np.linalg.norm
def mins(g1, g2):
    D, Q, G = th.cones(up(g1), up(g2)); return [float(torch.linalg.eigvalsh(0.5 * (P + P.conj().T)).min()) for P in (D, Q, G)]
print("eta | E closure | E exact | dE | |dg1|/|g1| | |dg2|/|g2| | Tr g1 | max |occ err| | min D/Q/G closure | exact")
for eta in ("0.05", "0.015", "0.005", "0.0015", "0.0005"):
    rho = z["rho_" + eta]; y = z["y_" + eta]
    g2x = rdm_of_rho(rho, dets, M, 2); g1x = rdm_of_rho(rho, dets, M, 1)
    g2c = th.from_mat2(up(hm(y[:n2]))).cpu().numpy(); g1c = th.g1_of(up(g2c)).cpu().numpy()
    Ec, Ex = E(g1c, g2c), E(g1x, g2x)
    assert abs(Ex - np.real(np.trace(Hs @ rho))) < 1e-8, (Ex, np.real(np.trace(Hs @ rho)))
    oc, ox = np.sort(np.linalg.eigvalsh(g1c))[::-1], np.sort(np.linalg.eigvalsh(g1x))[::-1]
    print("%s | %.6f | %.6f | %+.6f | %.4f | %.4f | %.6f | %.4f | %s | %s" % (eta, Ec, Ex, Ec - Ex, nrm(g1c - g1x) / nrm(g1x), nrm(g2c - g2x) / nrm(g2x),
          np.trace(g1c).real, np.abs(oc - ox).max(), " ".join("%.2e" % m for m in mins(g1c, g2c)), " ".join("%.2e" % m for m in mins(g1x, g2x))))
    if eta == "0.0005":
        print("  natural occupations closure:", np.round(oc, 4)); print("  natural occupations exact:  ", np.round(ox, 4))
        Eh = lambda a: float(np.real(np.einsum("pq,pq", h, a))); print("  one-body energy err %+.6f ; two-body energy err %+.6f" % (Eh(g1c) - Eh(g1x), (Ec - Eh(g1c)) - (Ex - Eh(g1x))))
