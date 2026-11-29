#!/usr/bin/env python3
"""Short-time (moment) sum rules of the closures' dipole linear response, from EXACT states.

Linear response to a wavefunction kick U = exp(-i kappa mu_x):  r(t) = d/dkappa <mu_x>(t) at kappa=0.
Exact:  r(t) = -i Tr(rho [mu(t), mu]),  R_n = d^n r/dt^n (0) = -i^{n+1} Tr(rho [ad_H^n mu, mu]),  ad_H X = [H, X].
For a stationary state R_{2m} = 0;  R_{2m+1} = 2 (-1)^{m+1} sum_{a<b} (w_a - w_b) w_ba^{2m+1} |mu_ab|^2 (moments M_{2m+1}).
Closures are propagated from the exact RDMs of the +/-kappa kicked state (kappa = 1e-3, symmetric difference);
R_n are read from a degree-10 polynomial fit over t in [0, 0.4] a.u. (RK4, dt = 2e-3). The fit is validated on the
exact trajectory itself.
Variants (all bath-free):
  rank2/F0      dX/dt = F0(X), X = 2 gamma_2, lambda_3 = 0                                  (reversible)
  rank2/F0+P    dX/dt = F0 + delta_hard(X): min-norm correction making Tr_2 rate = exact gamma_1 EOM   (reversible)
  rank2/run     as used in the runs: dX = F0 + delta, delta relaxing (tau=0.5) to delta_hard with the D/Q/G barrier
  rank3         d gamma_3/dt with gamma_4 = sep_4(gamma_1, lambda_2, lambda_3), lambda_4 = 0      (reversible)
  rank3+P       rank3 + min-norm correction making Tr_3 rate/(N-2) = exact gamma_2 EOM given (gamma_2, gamma_3)
usage: tools/sumrules.py"""
import os, sys, time
os.environ["BATH_ETA"] = "0"
import numpy as np, scipy.linalg as sla, torch
sys.path.insert(0, "."); sys.path.insert(0, "tools")
import rank3_flow as r3
import rank3_bath as rb
from rank3_flow import C, dev
import commutator_structure as cs
from commutator_k3 import pair_k2
from thermalize import Thermal, up
import bath_reference as br
br.ETA = 0.0
torch.set_grad_enabled(False)
nrm = lambda a: float(torch.linalg.norm(a)) if torch.is_tensor(a) else float(np.linalg.norm(a))

S = r3.system("H4"); M, N, h, V, dets, Hs, es, Ue, Mu, mu1 = (S[k] for k in ("M", "N", "h", "V", "dets", "Hs", "es", "Ue", "Mu", "mu1"))
A = r3.fock_annihilators(M); T = lambda a: torch.as_tensor(a, dtype=C, device=dev)
mu1t = T(mu1)
F3 = r3.Rank3Flow(h, V, N); P3 = rb.Packer(M, 3); P2 = rb.Packer(M, 2)
# rank-2 machinery (Thermal with bath strength 0)
base = type("B", (), {})(); base.h, base.V, base.M, base.N, base.P = h, V, M, N, cs.pairs(M); base.nP = len(base.P)
base.gradE = pair_k2(h, 0 * V, M) / (2 * (N - 1)) + pair_k2(0 * h, V, M) / 2
base.B = np.zeros((1, base.nP, base.nP)); base.QB = base.GB = np.zeros((1, 1, 1)); base.Cpinv = np.zeros((1, 1)); base.Z = np.zeros((1, 1)); base.n2 = 1
A1 = [mu1.astype(complex)]
th = Thermal(base, A1, 0.5, 0.5, 1e4, 1e-3)

def rdms(rho, ks=(1, 2, 3, 4)):
    return r3.rdms_of_rho(rho, dets, M, ks, A)

def rec3_of(g2):                       # gamma_3 with lambda_3 = 0, from (gamma_1, lambda_2) of gamma_2
    g1 = torch.einsum("psqs->pq", g2) / (N - 1); tab = {("G", 1): g1}
    tab[("L", 2)] = g2 - F3._sum(F3.sep[2], tab); return F3._sum(F3.sep[3], tab)

# ---------------- rate functions
def r2_F0(y):
    g2 = y[0]; g1 = th.g1_of(g2); return (th.from_mat2(th.F0(g1, g2)),)
def delta_hard(g2, Fb):
    g1 = th.g1_of(g2); r = th.hvec(th.exact_g1dot(g1, g2) - th.g1_of(th.from_mat2(Fb)))
    return torch.einsum("i,iab->ab", (th.CCd_inv_c @ r).to(C), th._adj_c)
def r2_F0P(y):
    g2 = y[0]; g1 = th.g1_of(g2); Fb = th.F0(g1, g2); return (th.from_mat2(Fb + delta_hard(g2, Fb)),)
def r2_run(y):
    a, b = th.rhs(y[0], y[1]); return (a, b)
def r3_rate(y):
    return (F3.rate_herm(y[0]),)
# contraction projector for rank 3: min-norm (in packed-triple metric) correction so Tr_3(rate)/(N-2) = rate2(g2, g3)
def c3(g3): return torch.einsum("pvsqws->pvqw", g3) / (N - 2)
t0 = time.time()
Cm = np.zeros((P2.nv, P3.nv))
for i in range(P3.nv):
    e = np.zeros(P3.nv); e[i] = 1.0; Cm[:, i] = P2.hv(P2.pack(c3(P3.unpack(T(P3.hm(e))))).cpu().numpy())
Cp = np.linalg.pinv(Cm, rcond=1e-10)
print("rank-3 contraction map %s, rank %d, built in %.0fs" % (Cm.shape, np.linalg.matrix_rank(Cm, 1e-10), time.time() - t0), flush=True)
def r3P(y):
    g3 = y[0]; F = F3.rate_herm(g3); g2 = c3(g3)
    res = P2.hv(P2.pack(F3.rate2(g2, g3) - c3(F)).cpu().numpy())
    return (F + P3.unpack(T(P3.hm(Cp @ res))),)

def mu_of2(y): return float(torch.einsum("pq,pq->", mu1t, th.g1_of(y[0])).real)
def mu_of3(y): return float(torch.einsum("pq,pq->", mu1t, F3.lower(y[0])[0]).real)

def rk4(f, y, dt):
    k1 = f(y); k2 = f(tuple(a + .5 * dt * b for a, b in zip(y, k1))); k3 = f(tuple(a + .5 * dt * b for a, b in zip(y, k2))); k4 = f(tuple(a + dt * b for a, b in zip(y, k3)))
    return tuple(a + dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4) for a, b1, b2, b3, b4 in zip(y, k1, k2, k3, k4))

DT, TE, KAP, DEG = 2e-3, 0.4, 1e-3, 10
tg = np.arange(int(round(TE / DT)) + 1) * DT
def derivs(r, nmax=5):
    p = np.polynomial.Polynomial.fit(tg, r, DEG, domain=[-TE, TE])      # symmetric domain keeps t=0 well conditioned
    return np.array([p.deriv(n)(0.0) if n else p(0.0) for n in range(nmax + 1)])

def traj(f, y, mu_of):
    out = [mu_of(y)]
    for _ in range(len(tg) - 1): y = rk4(f, y, DT); out.append(mu_of(y))
    return np.array(out)

Ukp, Ukm = sla.expm(-1j * KAP * Mu), sla.expm(1j * KAP * Mu)
adH = lambda X: Hs @ X - X @ Hs
def exact_R(rho, nmax=5):
    out, X = [], Mu.copy()
    for n in range(nmax + 1):
        out.append((-(1j ** (n + 1)) * np.trace(rho @ (X @ Mu - Mu @ X))).real); X = adH(X)
    return np.array(out)

w = np.exp(-(es - es[0]) / 0.5); w /= w.sum()
states = {"ground (pure)": np.outer(Ue[:, 0], Ue[:, 0].conj()), "Gibbs kT=0.5 (mixed)": (Ue * w) @ Ue.conj().T}
results = {}
for sname, rho in states.items():
    print("\n================ %s" % sname, flush=True)
    rp, rm = Ukp @ rho @ Ukp.conj().T, Ukm @ rho @ Ukm.conj().T
    Gp, Gm = rdms(rp), rdms(rm); G0 = rdms(rho)
    # cumulant sizes
    g1, g2, tab = F3.lower(G0[3]); l3 = tab[("L", 3)]; l4 = G0[4] - F3.sep4(tab)
    print("|lambda_3| %.3f  |lambda_4| %.3f  |Tr lambda_3| %.3f  |Tr lambda_4| %.3f  |Tr Tr lambda_4| %.3f" % (nrm(l3), nrm(l4),
          nrm(torch.einsum("pvsqws->pvqw", l3)), nrm(torch.einsum("pvxsqwys->pvxqwy", l4)), nrm(torch.einsum("pvstqwst->pvqw", l4))))
    Rex = exact_R(rho)
    # fit validation on the exact trajectory
    U1 = sla.expm(-1j * DT * Hs)
    def ex_traj(r):
        out = []
        for _ in tg: out.append(np.trace(Mu @ r).real); r = U1 @ r @ U1.conj().T
        return np.array(out)
    Rfit = derivs((ex_traj(rp) - ex_traj(rm)) / (2 * KAP))
    print("exact R_n (commutators):  " + "  ".join("%+.6e" % x for x in Rex))
    print("exact R_n (fit of traj):  " + "  ".join("%+.6e" % x for x in Rfit))
    res = {"exact": Rex, "exact(fit)": Rfit}
    # ---- engine checks at the kicked state (kick 0.3, rates nonzero)
    Uk = sla.expm(-1j * 0.3 * Mu); rk = Uk @ rho @ Uk.conj().T; Gk = rdms(rk); Gd = rdms(-1j * (Hs @ rk - rk @ Hs))
    F0r = r2_F0((Gk[2],))[0]; F0Pr = r2_F0P((Gk[2],))[0]
    g2eff = torch.einsum("pvsqws->pvqw", rec3_of(Gk[2])) / (N - 2)
    print("rank2 at kicked exact state: |F0 - exact g2dot|/|g2dot| %.3e ; |Tr_2 F0/(N-1) - exact g1dot| %.3e ; with delta_hard %.3e (|g1dot| %.3e)"
          % (nrm(F0r - Gd[2]) / nrm(Gd[2]), nrm(th.g1_of(F0r) - Gd[1]), nrm(th.g1_of(F0Pr) - Gd[1]), nrm(Gd[1])))
    print("   prediction: Tr_2 F0/(N-1) == exact gamma_1 EOM driven by gamma_2^eff = Tr_3 gamma_3^rec/(N-2):  |diff| %.3e ; |gamma_2^eff - gamma_2| %.3e"
          % (nrm(th.g1_of(F0r) - th.exact_g1dot(th.g1_of(Gk[2]), g2eff)), nrm(g2eff - Gk[2])))
    R3r = F3.rate_herm(Gk[3]); R3P = r3P((Gk[3],))[0]
    g1k, g2k, tabk = F3.lower(Gk[3]); g3eff = torch.einsum("pvxsqwys->pvxqwy", F3.sep4(tabk)) / (N - 3)
    print("rank3 at kicked exact state: |rate - exact g3dot|/|g3dot| %.3e ; |Tr_3 rate/(N-2) - exact g2dot|/|g2dot| %.3e (projected %.3e) ; |g1dot err| %.3e (projected %.3e)"
          % (nrm(R3r - Gd[3]) / nrm(Gd[3]), nrm(c3(R3r) - Gd[2]) / nrm(Gd[2]), nrm(c3(R3P) - Gd[2]) / nrm(Gd[2]),
             nrm(torch.einsum("psqs->pq", c3(R3r)) / (N - 1) - Gd[1]), nrm(torch.einsum("psqs->pq", c3(R3P)) / (N - 1) - Gd[1])))
    print("   prediction: Tr_3 rate/(N-2) == exact gamma_2 EOM driven by gamma_3^eff = Tr_4 gamma_4^rec/(N-3):  |diff| %.3e ; |gamma_3^eff - gamma_3| %.3e"
          % (nrm(c3(R3r) - F3.rate2(g2k, g3eff)), nrm(g3eff - Gk[3])))
    # ---- closure derivatives
    for name, f, mk, mo in (("rank2/F0", r2_F0, lambda G: (G[2],), mu_of2),
                            ("rank2/F0+P", r2_F0P, lambda G: (G[2],), mu_of2),
                            ("rank2/run", r2_run, lambda G: (G[2], torch.zeros((base.nP, base.nP), dtype=C, device=dev)), mu_of2),
                            ("rank3", r3_rate, lambda G: (G[3],), mu_of3),
                            ("rank3+P", r3P, lambda G: (G[3],), mu_of3)):
        t1 = time.time()
        r = (traj(f, mk(Gp), mo) - traj(f, mk(Gm), mo)) / (2 * KAP)
        res[name] = derivs(r)
        print("%-12s R_n:  " % name + "  ".join("%+.6e" % x for x in res[name]) + "   (%.0fs)" % (time.time() - t1), flush=True)
    results[sname] = res
np.save("results/sumrules_H4.npy", results, allow_pickle=True)
print("\nRelative errors |R_n - R_n^exact| / |R_n^exact| for odd n; absolute R_n for even n (exact 0)")
for sname, res in results.items():
    print("== %s" % sname); Rx = res["exact"]
    for name, R in res.items():
        if name == "exact": continue
        print("  %-12s " % name + "  ".join(("n=%d %.2e" % (n, abs(R[n] - Rx[n]) / abs(Rx[n]))) if n % 2 else ("n=%d [%+.1e]" % (n, R[n])) for n in range(1, 6)))
