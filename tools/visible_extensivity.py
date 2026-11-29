#!/usr/bin/env python3
r"""Extensivity screen (CLAUDE.md screen 2) of the (X, Phi) flows at the RATE level, on product states of the
direct-sum system H3 (+) B (tools/visible_systems.py), against the isolated H3.
For non-interacting fragments every cumulant is block-additive, so for an extensive closure
  (i)  the rate of lambda_2 = gamma_2 - (gamma_1 gamma_1 - exchange) and of Phi must vanish on every element whose
       indices are not all in one fragment, and the gamma_1 rate must have no A-B block;
  (ii) the all-A block of those rates must equal the rate of the isolated fragment A (no spectator dependence).
Inputs are exactly additive: X from the product state, Phi = c x (exact Phi of the product state), c = 1 and 0.5
(c = 0.5 takes the model off the exact manifold while keeping the inputs additive).
usage: VIS_SYSTEM=H3 tools/visible_extensivity.py ; VIS_SYSTEM=H3+H tools/visible_extensivity.py
       -> results/visible_extensivity_{H3,H3+H}.npz, results/visible_extensivity.{log,json}"""
import sys, json
exec(open("tools/visible_flow.py").read().split("\n# ==== END LIBRARY")[0])
import visible_systems as vs
assert LEVELS == 1
SA = S if SYSTEM == "H3" else S["SA"]; MA = SA["M"]
def raw_rate(y):          # (X, Phi) without the P_perp projection of the Phi rate (diagnostic: is the lift itself extensive?)
    g2, phi = y; g1, tab = cum2(g2); F0m = th.F0(g1, g2); dH = delta_H(g1, g2, F0m); F = F0m + dH + mat2(phi[:n2v]); g2d = th.from_mat2(F)
    v = phi.clone(); v[:n2v] = vec2(dH + mat2(phi[:n2v])); tab[("L", 3)] = ten3(LIFT @ v)
    return g2d, Bt @ vec3(lambda3_rate(tab, th.g1_of(g2d), g2d))
flows = {"(X,Phi) no P_perp": raw_rate, "(X,Phi)+T": vis_rate, "(X,Phi)": vis_rate_noT, "F0+delta_H+T": f0H_T_rate, "F0+delta_H": f0H_rate, "F0+P": f0P_rate}
res = {}
for st, (rA, rB) in vs.fragment_states(SA).items():
    rho = rA if SYSTEM == "H3" else vs.product_rho(S, rA, rB)
    G = rdms(rho, (2, 3)); phi0, Phi, l3 = exact_phi(G); g1, tab = cum2(G[2])
    for c in (1.0, 0.5):
        for name, f in flows.items():
            g2d, phid = f((G[2], c * phi0)); l2d = g2d - dsum(F3.sep[2], tab, {("G", 1): th.g1_of(g2d)})
            res["%s|%g|%s" % (st, c, name)] = dict(g1d=th.g1_of(g2d).cpu().numpy(), l2d=l2d.cpu().numpy(), Phid=mat2(phid[:n2v]).cpu().numpy())
    res["%s|exact" % st] = dict(Phi=Phi.cpu().numpy(), l3=nrm(l3), mins=cone_mins(G[2]))
np.savez("results/visible_extensivity_%s.npz" % SYSTEM, res=np.array(res, dtype=object))
if SYSTEM == "H3+H":
    iso = np.load("results/visible_extensivity_H3.npz", allow_pickle=True)["res"].item()
    A = np.arange(M) < MA; pairs = base.P; pA = np.array([p < MA and v < MA for p, v in pairs]); pB = np.array([p >= MA and v >= MA for p, v in pairs])
    same4 = np.einsum("p,v,q,w->pvqw", A, A, A, A) | np.einsum("p,v,q,w->pvqw", ~A, ~A, ~A, ~A)
    blockP = np.outer(pA, pA) | np.outer(pB, pB); out = {}
    for st in ("pure", "mixed"):
        e = res["%s|exact" % st]
        print("\n=== %s product state: min eig D/Q/G %.1e %.1e %.1e ; |lambda_3| %.4f ; embedding check |exact Phi outside the fragment blocks| %.1e (|Phi| %.4f) ; |Phi_AA - Phi_isolated| %.1e"
              % (st, *e["mins"], e["l3"], np.linalg.norm(e["Phi"][~blockP]), np.linalg.norm(e["Phi"]), np.linalg.norm(e["Phi"][np.ix_(pA, pA)] - iso["%s|exact" % st]["Phi"])))
        for c in (1.0, 0.5):
            for name in flows:
                r = res["%s|%g|%s" % (st, c, name)]; r0 = iso["%s|%g|%s" % (st, c, name)]
                row = dict(cross_g1=float(np.linalg.norm(r["g1d"][np.ix_(A, ~A)])), cross_l2=float(np.linalg.norm(r["l2d"][~same4])), cross_Phi=float(np.linalg.norm(r["Phid"][~blockP])),
                           spect_g1=float(np.linalg.norm(r["g1d"][np.ix_(A, A)] - r0["g1d"])), spect_l2=float(np.linalg.norm(r["l2d"][np.ix_(A, A, A, A)] - r0["l2d"])),
                           spect_Phi=float(np.linalg.norm(r["Phid"][np.ix_(pA, pA)] - r0["Phid"])), n_l2=float(np.linalg.norm(r0["l2d"])), n_Phi=float(np.linalg.norm(r0["Phid"])))
                out["%s|%g|%s" % (st, c, name)] = row
                print("  c=%.1f %-17s cross-fragment: |g1dot_AB| %.1e |l2dot| %.1e |Phidot| %.1e ; spectator change of the A block: |g1dot| %.1e |l2dot| %.1e (of %.3f) |Phidot| %.1e (of %.3f)"
                      % (c, name, row["cross_g1"], row["cross_l2"], row["cross_Phi"], row["spect_g1"], row["spect_l2"], row["n_l2"], row["spect_Phi"], row["n_Phi"]))
    json.dump(out, open("results/visible_extensivity.json", "w"), indent=1)
