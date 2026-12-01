"""Rung-1 static functional in the grand-canonical ensemble, parametrised by a one-body generator K_1 (so it has a zero-temperature limit).
H4/STO-3G, M = 8 spin orbitals, Fock space 2^8;  H(g) = h + g V;  mu chosen so the exact state has <N> = 4.
Variables: K_1 (8x8 real symmetric).  eps_k, U = eigen-decomposition of K_1;  n_k = 1/(exp(eps_k)+1);  gamma_1 = U n U^T.
Slaved pair cumulant (natural-orbital basis, first order):  lambda'_{kl,mn} = -beta g w_{klmn} V'_{kl,mn},
   w = (B-A)/(ln B - ln A),  A = n_k n_l (1-n_m)(1-n_n),  B = (1-n_k)(1-n_l) n_m n_n   (so ln(B/A) = eps_k+eps_l-eps_m-eps_n).
Functional (this is B2's grand potential with lambda_2 eliminated at its stationary value):
   Omega~(K_1) = h.gamma_1 + (g/2) V.gamma_1 gamma_1 - mu N - T S_1(n) - (beta g^2 / 2) sum_{k<l,m<n} w_{klmn} V'_{kl,mn}^2 .
'HF' = the same without the last term.  Energies: E = h.gamma_1 + (g/4) V.(gamma_1^gamma_1 + lambda_2).
Zero-temperature references printed at every beta (meaningful at large beta): MP2 on the HF solution, exact N = 4 ground state.
usage: BETAS="2 5 10 20 40" tools/rung1_static.py [g ...]"""
import sys, os, itertools, numpy as np, torch
from scipy.optimize import brentq
sys.path.insert(0, "."); sys.path.insert(0, "tools")
import rank3_flow as r3
GS = [float(a) for a in sys.argv[1:]] or [1.0, 0.3]; BETAS = [float(b) for b in os.environ.get("BETAS", "2 5 10 20 40").split()]
S = r3.system("H4"); M = S["M"]; h = np.real(S["h"]); V = np.real(S["V"]); Nbar = 4.0
A = r3.fock_annihilators(M, device="cpu").numpy().real; Ad = A.transpose(0, 2, 1); dim = 1 << M
Nop = sum(Ad[p] @ A[p] for p in range(M)); P2 = np.array([A[u] @ A[q] for q in range(M) for u in range(M)]); P2d = P2.transpose(0, 2, 1)
H1 = np.einsum("pq,pab,qbc->ac", h, Ad, A, optimize=True); HV = 0.25 * np.einsum("ij,iab,jbc->ac", V.reshape(M * M, M * M), P2d, P2, optimize=True)
nel = np.rint(np.diag(Nop)).astype(int); blk = np.where(nel == 4)[0]
pairs = list(itertools.combinations(range(M), 2)); pi_ = np.array(pairs)
def exact(g_, mu, beta):
    w, U = np.linalg.eigh(H1 + g_ * HV - mu * Nop); p = np.exp(-beta * (w - w[0])); Z = p.sum(); p /= Z; return (U * p) @ U.T, w[0] - np.log(Z) / beta
def rdms(rho):
    g1 = np.einsum("pab,qbc,ca->pq", Ad, A, rho, optimize=True); g2 = np.einsum("iab,jbc,ca->ij", P2d, P2, rho, optimize=True).reshape(M, M, M, M); return g1, g2
wedge = lambda g1: np.einsum("pq,tu->ptqu", g1, g1) - np.einsum("pu,tq->ptqu", g1, g1)
def cones(g1, g2):                                   # smallest eigenvalues of D, Q, G from gamma_1, gamma_2 (g2[p,t,q,u] = <a+_p a+_t a_u a_q>)
    I = np.eye(M); D = g2[pi_[:, 0], pi_[:, 1]][:, pi_[:, 0], pi_[:, 1]]
    Q = (np.einsum("qs,pr->pqrs", I, I) - np.einsum("ps,qr->pqrs", I, I) - np.einsum("qs,rp->pqrs", I, g1) + np.einsum("ps,rq->pqrs", I, g1) + np.einsum("qr,sp->pqrs", I, g1) - np.einsum("pr,sq->pqrs", I, g1) + np.einsum("srqp->pqrs", g2))
    Q = Q[pi_[:, 0], pi_[:, 1]][:, pi_[:, 0], pi_[:, 1]]; G = (np.einsum("qs,pr->pqrs", I, g1) - np.einsum("psrq->pqrs", g2)).reshape(M * M, M * M)
    return [np.linalg.eigvalsh(0.5 * (X + X.T)).min() for X in (D, Q, G)]
rho, _ = exact(1.0, 0.1, 2.0); g1, g2 = rdms(rho); Gd = np.einsum("iab,jbc,ca->ij", np.array([Ad[p] @ A[q] for p in range(M) for q in range(M)]), np.array([Ad[s] @ A[r] for r in range(M) for s in range(M)]), rho, optimize=True)
Qd = np.einsum("iab,jbc,ca->ij", np.array([A[p] @ A[q] for p, q in pairs]), np.array([Ad[s] @ Ad[r] for r, s in pairs]), rho, optimize=True); Dd = np.einsum("iab,jbc,ca->ij", np.array([Ad[p] @ Ad[q] for p, q in pairs]), np.array([A[s] @ A[r] for r, s in pairs]), rho, optimize=True)
print("check cone formulas against direct evaluation (D, Q, G min eig): formula %s direct %s" % (np.round(cones(g1, g2), 8), np.round([np.linalg.eigvalsh(X).min() for X in (Dd, Qd, Gd)], 8)))
R64 = torch.float64; ht = torch.tensor(h, dtype=R64); Vt = torch.tensor(V, dtype=R64); iu = torch.triu_indices(M, M); sp = torch.nn.functional.softplus
class EighDeg(torch.autograd.Function):
    @staticmethod
    def forward(ctx, X): w, U = torch.linalg.eigh(X); ctx.save_for_backward(w, U); return w, U
    @staticmethod
    def backward(ctx, gw, gU):
        w, U = ctx.saved_tensors; d = w[None, :] - w[:, None]; F = torch.where(d.abs() > 1e-8, 1 / torch.where(d.abs() > 1e-8, d, torch.ones_like(d)), torch.zeros_like(d))
        inner = torch.zeros_like(U) if gU is None else F * (U.T @ gU)
        if gw is not None: inner = inner + torch.diag(gw)
        gA = U @ inner @ U.T; return 0.5 * (gA + gA.T)
def functional(x, g_, mu, beta, corr):
    K1 = torch.zeros(M, M, dtype=R64); K1[iu[0], iu[1]] = x; K1 = K1 + K1.T - torch.diag(torch.diag(K1)); e, U = EighDeg.apply(K1)
    n = torch.sigmoid(-e); ln, lb = -sp(e), -sp(-e); g1 = (U * n) @ U.T; S1 = -(n * ln + (1 - n) * lb).sum()
    Emf = (ht * g1).sum() + 0.5 * g_ * torch.einsum("ptqu,pq,tu->", Vt, g1, g1); Nn = n.sum(); lam = torch.zeros(M, M, M, M, dtype=R64); Ec = torch.zeros((), dtype=R64); pen = torch.zeros((), dtype=R64)
    if corr:
        Vp = torch.einsum("pk,tl,ptqu,qm,un->klmn", U, U, Vt, U, U)
        lnA = ln[:, None, None, None] + ln[None, :, None, None] + lb[None, None, :, None] + lb[None, None, None, :]; lnB = lb[:, None, None, None] + lb[None, :, None, None] + ln[None, None, :, None] + ln[None, None, None, :]
        d = (lnB - lnA).abs(); sm = d < 1e-6; w = torch.exp(torch.maximum(lnA, lnB)) * torch.where(sm, 1 - d / 2, -torch.expm1(-d) / torch.where(sm, torch.ones_like(d), d))
        lp = -beta * g_ * w * Vp; Ec = 0.25 * g_ * (Vp * lp).sum(); pen = (lp ** 2 / w.clamp_min(1e-300)).sum() / 8 / beta            # T * (1/2) sum_{k<l,m<n} lam^2 / w
        lam = torch.einsum("pk,tl,klmn,qm,un->ptqu", U, U, lp, U, U)
    E = Emf + Ec; return E - mu * Nn - S1 / beta + pen, E, Nn, S1, g1, lam, e
def solve(x0, *a):
    x = x0.clone().requires_grad_(True); opt = torch.optim.LBFGS([x], lr=1.0, max_iter=3000, tolerance_grad=1e-11, tolerance_change=1e-16, history_size=40, line_search_fn="strong_wolfe")
    def closure():
        opt.zero_grad(); f = functional(x, *a)[0]; f.backward(); return f
    opt.step(closure); f = functional(x, *a); gr = torch.autograd.grad(f[0], x)[0]; return x.detach(), f, float(gr.norm())
for g_ in GS:
    eg = np.linalg.eigvalsh((H1 + g_ * HV)[np.ix_(blk, blk)])[0]
    for beta in BETAS:
        mu = brentq(lambda m: np.trace(exact(g_, m, beta)[0] @ Nop) - Nbar, -6, 6, xtol=1e-13); rho, Om = exact(g_, mu, beta); g1x, g2x = rdms(rho); Ex = float(np.trace(rho @ (H1 + g_ * HV)))
        x0 = torch.tensor(beta * (h + g_ * np.einsum("ptqu,tu->pq", V, g1x) - mu * np.eye(M)), dtype=R64)[iu[0], iu[1]]
        xh, fh, grh = solve(x0, g_, mu, beta, False); xb, fb, grb = solve(xh, g_, mu, beta, True)
        g1h = fh[4].detach().numpy(); F = h + g_ * np.einsum("ptqu,tu->pq", V, g1h); ef, Cf = np.linalg.eigh(F); Vf = np.einsum("pi,tj,ptqu,qa,ub->ijab", Cf[:, :4], Cf[:, :4], V, Cf[:, 4:], Cf[:, 4:], optimize=True)
        Dn = ef[:4, None, None, None] + ef[None, :4, None, None] - ef[None, None, 4:, None] - ef[None, None, None, 4:]; e2 = 0.25 * g_ ** 2 * (Vf ** 2 / Dn).sum()
        g1b = fb[4].detach().numpy(); lamb = fb[5].detach().numpy(); g2b = wedge(g1b) + lamb; lamx = g2x - wedge(g1x); occ = lambda g: np.round(np.linalg.eigvalsh(g)[::2], 4)
        print("g = %.2f  beta = %g  mu = %.5f  (|grad| HF %.0e, rung 1 %.0e)" % (g_, beta, mu, grh, grb))
        print("   exact : Omega %.6f  E %.6f  |lambda_2| %.4f  occ %s  min eig D/Q/G %s" % (Om, Ex, np.linalg.norm(lamx) / 2, occ(g1x), np.round(cones(g1x, g2x), 5)))
        print("   HF    : dOmega %+.6f  dE %+.6f  dN %+.5f  occ %s" % (float(fh[0]) - Om, float(fh[1]) - Ex, float(fh[2]) - Nbar, occ(g1h)))
        print("   rung 1: dOmega %+.6f  dE %+.6f  dN %+.5f  |lambda_2| %.4f  |dgamma_1| %.5f  |dlambda_2| %.5f  occ %s  min eig D/Q/G %s" % (
            float(fb[0]) - Om, float(fb[1]) - Ex, float(fb[2]) - Nbar, np.linalg.norm(lamb) / 2, np.linalg.norm(g1b - g1x), np.linalg.norm(lamb - lamx) / 2, occ(g1b), np.round(cones(g1b, g2b), 5)))
        print("   correlation energy E - E_HF: rung 1 %.6f | exact (same beta) %.6f | zero-T MP2 on this HF %.6f | zero-T exact (N=4 ground - this HF) %.6f ; HF gap %.4f" % (
            float(fb[1]) - float(fh[1]), Ex - float(fh[1]), e2, eg - float(fh[1]), ef[4] - ef[3]), flush=True)
