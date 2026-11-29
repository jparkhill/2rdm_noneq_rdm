#!/usr/bin/env python3
r"""Linear stability of the (X, Phi) flow: Jacobian of the rate (no tangent term; it is inactive at Gibbs) in the
real coordinates (vec2(X), phi), at the EXACT unkicked FCI state with exact phi.  The rate is a polynomial of degree
<= 4 in (X, phi), so the 5-point stencil is exact up to round-off.  A reversible flow has eigenvalues in +/- pairs:
any eigenvalue off the imaginary axis is an exponential instability with rate max Re.  The exact state is not a
fixed point of the model; |rate| there is the static spurious drift.  For comparison the same for F0 + delta_H (X only).
usage: VIS_LEVELS=L [VIS_RCOND=r] tools/visible_jacobian.py [Gibbs|ground]  -> results/visible_jacobian_*.json"""
import sys, json
exec(open("tools/visible_flow.py").read().split("\n# ==== END LIBRARY")[0])
out = {"levels": LEVELS, "rcond": RCOND, "rank_B": RANK_B}
for sname in (sys.argv[1:] or ["Gibbs"]):
    G = rdms(state_rho(sname), (2, 3)); phi0 = exact_phi(G)[0]; x0 = vec2(th.to_mat2(G[2])); nx = n2v; hs = 0.05
    for nm, f, nphi in (("(X,Phi) L=%d" % LEVELS, make_rate_graph(False, True), n2v * LEVELS), ("F0+delta_H", make_rate_graph(False, False), 0)):
        if nm == "F0+delta_H" and (LEVELS > 1 or RCOND != 1e-8): continue
        def F(z):
            r = f((th.from_mat2(mat2(z[:nx])), z[nx:] if nphi else 0 * phi0)); return torch.cat([vec2(th.to_mat2(r[0])), r[1][:nphi]])
        z0 = torch.cat([x0, phi0[:nphi]]); n = len(z0); Jm = np.zeros((n, n)); t0 = time.time(); r0 = F(z0)
        for i in range(n):
            e = torch.zeros(n, dtype=torch.float64, device=dev); e[i] = hs
            Jm[:, i] = ((8 * (F(z0 + e) - F(z0 - e)) - (F(z0 + 2 * e) - F(z0 - 2 * e))) / (12 * hs)).cpu().numpy()
        ev = np.linalg.eigvals(Jm); gr = np.sort(ev.real)[::-1]
        d = dict(static_rate_X=float(torch.linalg.norm(r0[:nx])) * 2, static_rate_phi=float(torch.linalg.norm(r0[nx:])) * 2, max_re=float(gr[0]), n_unstable=int((ev.real > 1e-6).sum()),
                 top_re=[float(x) for x in gr[:6]], max_im=float(np.abs(ev.imag).max()), dim=n)
        out["%s|%s" % (sname, nm)] = d
        print("[L=%d rcond=%g] " % (LEVELS, RCOND) + "%-7s %-14s dim %d: static |dX/dt| %.3e |dPhi/dt| %.3e ; max Re(eig) %+.4f (e-folding %.1f a.u.), %d eigenvalues with Re > 1e-6 ; largest Re: %s ; max |Im| %.2f  (%.0fs)"
              % (sname, nm, n, d["static_rate_X"], d["static_rate_phi"], gr[0], 1 / max(gr[0], 1e-300), d["n_unstable"], " ".join("%.3f" % x for x in gr[:6]), d["max_im"], time.time() - t0), flush=True)
json.dump(out, open("results/visible_jacobian_L%d%s.json" % (LEVELS, "" if RCOND == 1e-8 else "_rc%g" % RCOND), "w"), indent=1)
