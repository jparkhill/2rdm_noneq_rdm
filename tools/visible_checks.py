#!/usr/bin/env python3
r"""Rate-level validation and screens of the (X, Phi) + tangent-flow EOM of tools/visible_flow.py (symbols there).
Ground truth is the FCI density matrix rho (70-dim sector) and -i[H, rho]; nothing here is compared in a circle.
  (1) engine: F0 vs Wick_2 with sep_3; F0 + Phi_exact = exact rate; delta_H = C^+ C Phi_exact; energy functional.
  (2) derivation of dPhi/dt: with EXACT lambda_3 and EXACT gamma_4 the formula must equal the exact dPhi/dt
      (finite difference of Phi along rho(t)); then the error of each approximation separately.
  (3) tangent term: isometry constants s_P, residual null-block rates vs number of sweeps, inertness at Gibbs.
  (4) Theta parity of every flow; (5) Lipschitz estimate (finite differences over 6 decades of displacement).
usage: tools/visible_checks.py  > results/visible_checks_H4.log"""
import sys, json
exec(open("tools/visible_flow.py").read().split("\n# ==== END LIBRARY")[0])
out = {}
Uk = sla.expm(-1j * 0.3 * Mu)
zero = lambda: torch.zeros((base.nP, base.nP), dtype=C, device=dev)
for sname in ("ground", "Gibbs"):
    for kick in (False, True):
        lab = ("kicked " if kick else "") + sname; rho = state_rho(sname); rho = Uk @ rho @ Uk.conj().T if kick else rho
        print("\n================ %s" % lab, flush=True)
        G = rdms(rho); Gd = rdms(-1j * (Hs @ rho - rho @ Hs), (1, 2, 3)); g2 = G[2]; g1, tab = cum2(g2)
        phi, Phi, l3 = exact_phi(G); Php = mat2(phi[:n2v]); F0m = th.F0(g1, g2); dH = delta_H(g1, g2, F0m)
        sc = max(nrm(th.to_mat2(Gd[2])), nrm(F0m))
        print("(1) |F0 - to_mat2(Wick_2(g2, sep_3))| %.1e ; |F0 + Phi_exact - exact rate| %.1e ; |delta_H - C^+C Phi_exact| %.1e ; |Phi| %.4f |Phi_perp| %.4f |delta_H| %.4f |F0| %.4f |exact rate| %.4f"
              % (nrm(F0m - th.to_mat2(F3.rate2(g2, rec3_of(g2)))), nrm(F0m + Phi - th.to_mat2(Gd[2])), nrm(dH - (Phi - Php)), nrm(Phi), nrm(Php), nrm(dH), nrm(F0m), nrm(th.to_mat2(Gd[2]))))
        print("    energy functional: |Re<gradE, X> - E(g1,g2)| %.1e ; <gradE, exact rate> %.1e ; <gradE, F0> %.2e"
              % (abs(float(torch.real(torch.trace(th.gradE.conj().T @ th.to_mat2(g2)))) - E_of(g2)), abs(float(torch.real(torch.trace(th.gradE.conj().T @ th.to_mat2(Gd[2]))))), float(torch.real(torch.trace(th.gradE.conj().T @ F0m)))))
        # visible fraction of lambda_3
        l3v = vis_project(l3)
        out.setdefault(lab, {})["visible_norm2_fraction"] = (nrm(l3v) / nrm(l3)) ** 2
        print("    |lambda_3| %.4f ; visible part |B^+ B lambda_3| %.4f (norm^2 fraction %.4f) ; |C_3[l3 - l3vis]| %.1e"
              % (nrm(l3), nrm(l3v), (nrm(l3v) / nrm(l3)) ** 2, nrm(C3mat(l3 - l3v))))
        # (2) exact dPhi/dt by finite differences of Phi along rho(t)
        hfd = 1e-3
        def Phi_at(t):
            Ut = (Ue * np.exp(-1j * es * t)) @ Ue.conj().T; return exact_phi(rdms(Ut @ rho @ Ut.conj().T, (2, 3)))[1]
        Phid_ex = (8 * (Phi_at(hfd) - Phi_at(-hfd)) - (Phi_at(2 * hfd) - Phi_at(-2 * hfd))) / (12 * hfd)
        g1d, g2d = Gd[1], Gd[2]
        def Phid(l3_in, g4=None):
            t = dict(tab); t[("L", 3)] = l3_in; return C3mat(lambda3_rate(t, g1d, g2d, g4))
        variants = {"exact lambda_3, exact gamma_4 (must be 0: derivation check)": Phid(l3, G[4]),
                    "exact lambda_3, lambda_4 = 0": Phid(l3),
                    "visible lambda_3 (lift), exact lambda_4 added": Phid(l3v) + (Phid(l3, G[4]) - Phid(l3)),
                    "visible lambda_3 (lift), lambda_4 = 0   [THE MODEL]": Phid(l3v),
                    "lambda_3 = 0 in the Phi equation (source only)": Phid(0 * l3),
                    "dPhi/dt = 0 (frozen Phi)": 0 * Phid_ex}
        nx = nrm(Phid_ex); nxp = nrm(P_perp(Phid_ex)); out[lab]["norm_dPhi_exact"] = nx
        print("(2) |dPhi/dt exact| %.4f (P_perp part %.4f)" % (nx, nxp))
        for k, v in variants.items():
            e = nrm(v - Phid_ex) / max(nx, 1e-300); ep = nrm(P_perp(v - Phid_ex)) / max(nxp, 1e-300)
            print("    %-62s abs err %.3e  rel %.3e  (P_perp part: rel %.3e)" % (k, nrm(v - Phid_ex), e, ep)); out[lab][k] = [nrm(v - Phid_ex), e, ep]
        # consistency: the model rate function reproduces these numbers
        y = (g2, phi); r = vis_rate_noT(y)
        print("    rate function: |X-rate - exact| %.1e ; |Phi_perp-rate - P_perp(model)| %.1e" % (nrm(th.to_mat2(r[0] - Gd[2])), nrm(mat2(r[1][:n2v]) - P_perp(variants["visible lambda_3 (lift), lambda_4 = 0   [THE MODEL]"]))))
        # (2b) second derivative of X: exact (from -[H,[H,rho]]) vs each model, by a 5-point stencil along the model's own flow
        Xdd_ex = th.to_mat2(rdms(-(Hs @ (Hs @ rho - rho @ Hs) - (Hs @ rho - rho @ Hs) @ Hs), (2,))[2])
        def Xdd(f, hh=1e-3):
            ydot = f(y); st = lambda a: th.to_mat2(f((y[0] + a * ydot[0], y[1] + a * ydot[1]))[0])
            return (8 * (st(hh) - st(-hh)) - (st(2 * hh) - st(-2 * hh))) / (12 * hh)
        for nm, f in (("(X,Phi) L=%d" % LEVELS, vis_rate_noT), ("F0+P", f0P_rate), ("F0+delta_H", f0H_rate)):
            e = nrm(Xdd(f) - Xdd_ex)
            print("(2b) |d2X/dt2 model - exact| %-14s abs %.3e  rel %.3e   (|d2X/dt2 exact| %.4f)" % (nm, e, e / max(nrm(Xdd_ex), 1e-300), nrm(Xdd_ex))); out[lab]["Xdd_err " + nm] = [e, nrm(Xdd_ex)]
        # (3) tangent term
        F = F0m + dH + Php
        for ns in (1, 2, 3, 6, 12):
            info = {}; Tt = tangent(g1, g2, F, nsweep=ns, info=info)
            print("(3) tangent, %2d sweeps: |T| %.3e ; soft null-block rate |g^1/2 Pdot g^1/2| D/Q/G before %.2e %.2e %.2e  after %.2e %.2e %.2e ; |C(T)| %.1e"
                  % (ns, nrm(Tt), *info["before"], *info["after"], float(torch.linalg.norm(th._C(Tt)))))
            out[lab]["tangent_ns%d" % ns] = [nrm(Tt)] + info["before"] + info["after"]
        print("    dense CPU tangent vs adjoint-map GPU tangent: |diff| %.1e" % nrm(tangent(g1, g2, F) - tangent_gpu(g1, g2, F)))
        info = {}; F0P = F0m + dH; tangent(g1, g2, F0P, info=info)
        print("    same for F0 + delta_H (no Phi): before %.2e %.2e %.2e  after %.2e %.2e %.2e" % (*info["before"], *info["after"]))
        print("    cone min eig D/Q/G: %.2e %.2e %.2e" % tuple(cone_mins(g2)))
        # (4) parity
        for nm, f in (("(X,Phi)+T", vis_rate), ("(X,Phi)", vis_rate_noT), ("F0+dH+T", f0H_T_rate), ("F0+P", f0P_rate)):
            a = f(y); b = f(theta(y))
            print("(4) Theta parity %-10s |Xdot(Theta y) + conj Xdot(y)| %.1e ; |Phidot(Theta y) - conj Phidot(y)| %.1e   (|Xdot| %.3f |Phidot| %.3f)"
                  % (nm, nrm(b[0] + a[0].conj()), nrm(b[1] + TH_SIGN * a[1]), nrm(a[0]), nrm(a[1])))
        # (5) Lipschitz estimate
        rng = np.random.default_rng(0); B = rng.normal(size=(base.nP,) * 2) + 1j * rng.normal(size=(base.nP,) * 2); B = T(B + B.conj().T); B = B / nrm(B)
        dg = th.from_mat2(P_perp(B)); r0 = vis_rate(y); res = []
        for s in (1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2):
            r1 = vis_rate((g2 + s * dg, phi)); res.append((nrm(r1[0] - r0[0]) + nrm(r1[1] - r0[1])) / (s * nrm(dg)))
        print("(5) Lipschitz quotient |rate(y + s d) - rate(y)|/|s d| for s = 1e-8..1e-2: " + " ".join("%.2e" % x for x in res))
        out[lab]["lipschitz_quotients"] = res
# isometry constants
rng = np.random.default_rng(1)
for i, nm in enumerate("DQG"):
    rat = []
    for _ in range(3):
        B = rng.normal(size=(base.nP,) * 2) + 1j * rng.normal(size=(base.nP,) * 2); B = P_perp(T(B + B.conj().T))
        Pd = th.cone_rates(B)[i]; A = (th.Ddot_adj, th.Qdot_adj, th.Gdot_adj)[i](Pd); rat.append(nrm(P_perp(A) - _S[i] * B) / nrm(B))
    print("isometry: cone %s  |P_perp adj Pdot(B) - s_P B|/|B| on contraction-free B: %s  (s_P = %.2f)" % (nm, " ".join("%.1e" % x for x in rat), _S[i]))
json.dump(out, open("results/visible_checks_H4_L%d.json" % LEVELS, "w"), indent=1)
