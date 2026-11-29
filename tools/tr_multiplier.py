#!/usr/bin/env python3
"""A time-reversal-invariant positivity multiplier for the rank-2 EOM (no bath), tested against the current one.

Time reversal Theta: X -> X* (h, V, mu real), t -> -t.  The lambda_3 = 0 flow obeys F0(X*) = -F0(X)*.
For an extended state (X, p) with Theta p = -p*, the flow  X' = A(X) + p,  p' = B(X)  is reversible iff
A(X*) = -A(X)* (A odd: built linearly from the rate) and B(X*) = B(X)* (B even: e.g. a potential gradient).
  CURRENT  X' = F0 + delta,  delta' = (-(delta - delta_hard(X)) - f_perp(X))/tau.   The -delta/tau friction and the
           relaxation toward the odd delta_hard(X) are both wrong-parity: not reversible.
  TR       X' = F0(X) + delta_hard(X) + p,   p' = -f_perp(X)/m,   p(0) = 0.
           delta_hard (odd) is algebraic; p is a momentum, f_perp an even potential force, no friction.
           f_perp = contraction-free part of grad phi,  phi = (kappa/2) sum_{P in D,Q,G} sum_i min(x_i(P), 0)^2,
           ONE-SIDED: zero force while every eigenvalue is >= 0, so it never acts on an exact state.
  F0+P     X' = F0(X) + delta_hard(X)   (no positivity term; reversible)
Parameters: kappa = 1e4, m = tau = 0.5 (current: softplus barrier kappa_neg = 1e4, eps = 1e-3).
Tests: (1) sum rules R_1..R_5 from exact states; (2) 50 a.u. from the kicked (0.3) pure ground state and kicked
Gibbs state: min eig D/Q/G, dipole error vs exact, energy drift; (3) numerical reversibility: propagate 10 a.u.,
apply Theta, propagate 10 a.u., apply Theta, compare with the start.
usage: tools/tr_multiplier.py"""
import sys
src = open("tools/sumrules.py").read().split("\nw = np.exp(")[0]
exec(src)
KAPPA, MASS = 1e4, 0.5
def cone_force(g1, g2):
    D, Q, G = th.cones(g1, g2); force = 0; mins = []
    for Pm, adj in ((D, th.Ddot_adj), (Q, th.Qdot_adj), (G, th.Gdot_adj)):
        x, U = torch.linalg.eigh(0.5 * (Pm + Pm.conj().T)); mins.append(float(x.min()))
        bp = torch.clamp(x, max=0.0)
        if float(bp.min()) < 0:
            A_P = KAPPA * (U * bp[None, :].to(C)) @ U.conj().T; force = force + adj(0.5 * (A_P + A_P.conj().T))
    if not torch.is_tensor(force): return torch.zeros((base.nP, base.nP), dtype=C, device=dev), mins
    yv = th.CCd_inv_c @ th._C_c(force)
    return force - torch.einsum("i,iab->ab", yv.to(C), th._adj_c), mins
def tr_rate(y):
    g2, p = y; g1 = th.g1_of(g2); F0 = th.F0(g1, g2); dh = delta_hard(g2, F0)
    fp, _ = cone_force(g1, g2)
    return (th.from_mat2(F0 + dh + p), -fp / MASS)
def cur_rate(y): return th.rhs(y[0], y[1])
zero_p = lambda: torch.zeros((base.nP, base.nP), dtype=C, device=dev)
dhard = lambda g2: delta_hard(g2, th.F0(th.g1_of(g2), g2))
variants = {"F0+P": (lambda y: r2_F0P((y[0],)) + (0 * y[1],), lambda G: (G, zero_p())),
            "current (slaved start)": (cur_rate, lambda G: (G, dhard(G))),
            "TR": (tr_rate, lambda G: (G, zero_p()))}
w = np.exp(-(es - es[0]) / 0.5); w /= w.sum()
states = {"ground (pure)": np.outer(Ue[:, 0], Ue[:, 0].conj()), "Gibbs kT=0.5 (mixed)": (Ue * w) @ Ue.conj().T}
E_of = lambda g2: float(np.real(np.einsum("pq,pq", h, th.g1_of(g2).cpu().numpy()) + 0.25 * np.einsum("pvqw,pvqw", V, g2.cpu().numpy())))

# ---------------- (1) sum rules
print("=== (1) sum rules: relative error for odd n, absolute R_n for even n (exact 0)")
for sname, rho in states.items():
    global DT, TE, DEG, tg
    DT, TE, DEG = (1e-4, 0.02, 7) if sname.startswith("ground") else (2e-3, 0.4, 10); tg = np.arange(int(round(TE / DT)) + 1) * DT
    rp, rm = Ukp @ rho @ Ukp.conj().T, Ukm @ rho @ Ukm.conj().T; Gp, Gm = rdms(rp, (2,)), rdms(rm, (2,)); Rx = exact_R(rho)
    nmax = 3 if sname.startswith("ground") else 5
    for name, (f, ini) in variants.items():
        R = derivs((traj(f, ini(Gp[2]), mu_of2) - traj(f, ini(Gm[2]), mu_of2)) / (2 * KAP))
        print("  %-22s %-24s " % (sname, name) + "  ".join(("R%d %.2e" % (n, abs(R[n] - Rx[n]) / abs(Rx[n]))) if n % 2 else ("R%d [%+.1e]" % (n, R[n])) for n in range(1, nmax + 1)), flush=True)

# ---------------- (2) propagation
print("\n=== (2) 50 a.u. from kicked (0.3) states, RK4 dt = 0.01")
Uk = sla.expm(-1j * 0.3 * Mu); dtp, Tp = 0.01, 50.0; ns = int(round(Tp / dtp)); U1 = sla.expm(-1j * dtp * Hs)
out = {}
for sname, rho in states.items():
    rk = Uk @ rho @ Uk.conj().T; G2 = rdms(rk, (2,))[2]
    G0 = rdms(rho, (2,))[2]; ex_min = [float(torch.linalg.eigvalsh(0.5 * (P + P.conj().T)).min()) for P in th.cones(th.g1_of(G0), G0)]
    r = rk.copy(); mex = []
    for k in range(ns + 1):
        if k % 50 == 0: mex.append(np.trace(Mu @ r).real)
        r = U1 @ r @ U1.conj().T
    mex = np.array(mex)
    print("  %s: exact clearance (unkicked) min eig D/Q/G %.1e %.1e %.1e" % (sname, *ex_min), flush=True)
    for name, (f, ini) in variants.items():
        y = ini(G2); E0 = E_of(y[0]); mus, mins, pmax = [], np.full(3, np.inf), 0.0; t0 = time.time(); bad = False
        for k in range(ns + 1):
            if k % 50 == 0:
                mus.append(mu_of2(y)); g1 = th.g1_of(y[0])
                mins = np.minimum(mins, [float(torch.linalg.eigvalsh(0.5 * (P + P.conj().T)).min()) for P in th.cones(g1, y[0])])
                pmax = max(pmax, nrm(y[1]))
                if not np.isfinite(mus[-1]): bad = True; break
            if k < ns: y = rk4(f, y, dtp)
        mus = np.array(mus); n_ = min(len(mus), len(mex))
        print("    %-24s min eig D/Q/G over run %+.2e %+.2e %+.2e | dipole rms err %.4f (exact osc %.4f) | E drift %+.1e | max|p or delta| %.2e | %s%.0fs"
              % (name, *mins, np.sqrt(np.mean((mus[:n_] - mex[:n_]) ** 2)), mex.std(), E_of(y[0]) - E0, pmax, "DIVERGED " if bad else "", time.time() - t0), flush=True)
        out["%s|%s" % (sname, name)] = mus
    out["%s|exact" % sname] = mex
np.save("results/tr_multiplier_H4.npy", out, allow_pickle=True)

# ---------------- (3) numerical reversibility
print("\n=== (3) reversibility: 10 a.u. forward, Theta, 10 a.u., Theta; |X_back - X_0| / |X_0|  (RK4 dt = 0.002)")
rho = states["ground (pure)"]; G2 = rdms(Uk @ rho @ Uk.conj().T, (2,))[2]
theta = lambda y: (y[0].conj(), -y[1].conj())
for name, (f, ini) in variants.items():
    y0 = ini(G2); y = y0
    for _ in range(5000): y = rk4(f, y, 0.002)
    fmin = min(float(torch.linalg.eigvalsh(0.5 * (P + P.conj().T)).min()) for P in th.cones(th.g1_of(y[0]), y[0]))
    y = theta(y)
    for _ in range(5000): y = rk4(f, y, 0.002)
    y = theta(y)
    print("  %-24s %.2e   (min cone eig at t = 10: %+.2e)" % (name, nrm(y[0] - y0[0]) / nrm(y0[0]), fmin), flush=True)
