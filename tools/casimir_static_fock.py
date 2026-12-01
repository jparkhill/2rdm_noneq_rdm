"""Grand-canonical static test of the second-order entropy functional (closure B2), H4/STO-3G, M = 8 spin orbitals, Fock space 2^8 = 256.
H(g) = sum h_pq a+_p a_q + (g/4) sum V_ptqu a+_p a+_t a_u a_q;  beta = 2;  mu(g) chosen so the EXACT state has <N> = 4.
Exact:  rho = exp(-beta (H - mu N)) / Z on the whole Fock space;  Omega = -T ln Z.
Models (variables gamma_1 [8x8 symmetric] and the cumulant lambda_2 [28x28 symmetric pair matrix], independent in Fock space;
        same beta and mu as exact; stationary point of  Omega~ = E - mu N - T S~ ):
  HF :  S~ = S_1(gamma_1),  lambda_2 = 0                    (thermal Hartree-Fock)
  B2 :  S~ = S_1(gamma_1) - (1/2) sum_{k<l,m<n} |lambda'_{kl,mn}|^2 / w,  w = logarithmic mean of n_k n_l (1-n_m)(1-n_n) and its reverse,
        lambda' = lambda_2 in the natural-orbital basis.
E = h.gamma_1 + (g/4) V.gamma_2, gamma_2 = gamma_1 ^ gamma_1 + lambda_2 (exact, linear in gamma_2).
PT2(bare): Taylor polynomial of the exact Omega(g) through g^2 about g = 0 at the same mu (numerical derivative of the exact Omega).
usage: tools/casimir_static_fock.py [g values ...]"""
import sys, itertools, numpy as np, torch, scipy.linalg as sla
from scipy.optimize import brentq
sys.path.insert(0, "."); sys.path.insert(0, "tools")
import rank3_flow as r3
GS = [float(a) for a in sys.argv[1:]] or [0.0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0]
S = r3.system("H4"); M = S["M"]; h = np.real(S["h"]); V = np.real(S["V"]); beta = 2.0; T = 1 / beta; Nbar = 4.0
A = r3.fock_annihilators(M, device="cpu").numpy().real; Ad = A.transpose(0, 2, 1); dim = 1 << M
Nop = sum(Ad[p] @ A[p] for p in range(M)); P2 = np.array([A[u] @ A[q] for q in range(M) for u in range(M)])       # P2[(q,u)] = a_u a_q
H1 = np.einsum("pq,pab,qbc->ac", h, Ad, A, optimize=True)
Vm = V.reshape(M * M, M * M); HV = 0.25 * np.einsum("ij,iab,jbc->ac", Vm, P2.transpose(0, 2, 1), P2, optimize=True)              # (1/4) V_ptqu (a_t a_p)^+... = a+_p a+_t a_u a_q
blk = np.where(np.isclose(np.diag(Nop), 4))[0]; print("check: N = 4 block of the Fock Hamiltonian vs sector FCI energies: %.1e" % np.abs(np.linalg.eigvalsh((H1 + HV)[np.ix_(blk, blk)]) - S["es"]).max())
def exact(g_, mu):
    w, U = np.linalg.eigh(H1 + g_ * HV - mu * Nop); p = np.exp(-beta * (w - w[0])); Z = p.sum(); p /= Z; rho = (U * p) @ U.T
    return rho, w[0] - T * np.log(Z), float(-(p * np.log(np.clip(p, 1e-300, 1))).sum())
def rdms(rho):
    g1 = np.einsum("pab,qbc,ca->pq", Ad, A, rho, optimize=True); X = np.einsum("jbc,ca->jba", P2, rho, optimize=True)
    g2 = np.einsum("iab,jba->ij", P2.transpose(0, 2, 1), X, optimize=True).reshape(M, M, M, M); return g1, g2                    # g2[p,t,q,u] = <a+_p a+_t a_u a_q>
wedge = lambda g1: np.einsum("pq,tu->ptqu", g1, g1) - np.einsum("pu,tq->ptqu", g1, g1)
R64 = torch.float64; ht = torch.tensor(h, dtype=R64); Vt = torch.tensor(V, dtype=R64); pairs = list(itertools.combinations(range(M), 2)); npair = len(pairs)
Lft = torch.zeros(M, M, M, M, npair, npair, dtype=R64)                                                                           # pair matrix -> antisymmetric 4-index tensor
for i, (p, t) in enumerate(pairs):
    for j, (q, u) in enumerate(pairs):
        for (a, b, s1) in ((p, t, 1), (t, p, -1)):
            for (c, d, s2) in ((q, u, 1), (u, q, -1)): Lft[a, b, c, d, i, j] = s1 * s2
class EighDeg(torch.autograd.Function):
    @staticmethod
    def forward(ctx, X): w, U = torch.linalg.eigh(X); ctx.save_for_backward(w, U); return w, U
    @staticmethod
    def backward(ctx, gw, gU):
        w, U = ctx.saved_tensors; d = w[None, :] - w[:, None]; F = torch.where(d.abs() > 1e-8, 1 / torch.where(d.abs() > 1e-8, d, torch.ones_like(d)), torch.zeros_like(d))
        inner = torch.zeros_like(U) if gU is None else F * (U.T @ gU)
        if gw is not None: inner = inner + torch.diag(gw)
        gA = U @ inner @ U.T; return 0.5 * (gA + gA.T)
iu = torch.triu_indices(M, M); ip = torch.triu_indices(npair, npair)
def unpack(x, corr):
    g1 = torch.zeros(M, M, dtype=R64); g1[iu[0], iu[1]] = x[:36]; g1 = g1 + g1.T - torch.diag(torch.diag(g1))
    if not corr: return g1, torch.zeros(M, M, M, M, dtype=R64)
    Lp = torch.zeros(npair, npair, dtype=R64); Lp[ip[0], ip[1]] = x[36:]; Lp = Lp + Lp.T - torch.diag(torch.diag(Lp)); return g1, torch.einsum("ptquij,ij->ptqu", Lft, Lp)
def pack(g1, lam): return torch.cat([torch.tensor(g1, dtype=R64)[iu[0], iu[1]], torch.tensor(np.array([[lam[p, t, q, u] for (q, u) in pairs] for (p, t) in pairs]), dtype=R64)[ip[0], ip[1]]])
def functional(x, g_, mu, corr):                                           # returns Omega~, E, N, S~
    g1, lam = unpack(x, corr); w, U = EighDeg.apply(g1); w = w.clamp(1e-12, 1 - 1e-12); wb = 1 - w; S1 = -(w * torch.log(w) + wb * torch.log(wb)).sum(); Sc = torch.zeros((), dtype=R64)
    if corr:
        lp = torch.einsum("pk,tl,ptqu,qm,un->klmn", U, U, lam, U, U); lw, lb = torch.log(w), torch.log(wb)
        lnA = lw[:, None, None, None] + lw[None, :, None, None] + lb[None, None, :, None] + lb[None, None, None, :]; lnB = lb[:, None, None, None] + lb[None, :, None, None] + lw[None, None, :, None] + lw[None, None, None, :]
        d = lnB - lnA; sm = d.abs() < 1e-6; Lm = torch.exp(lnA) * torch.where(sm, 1 + d / 2, torch.expm1(d) / torch.where(sm, torch.ones_like(d), d)); Sc = (lp ** 2 / Lm).sum() / 8
    g2 = torch.einsum("pq,tu->ptqu", g1, g1) - torch.einsum("pu,tq->ptqu", g1, g1) + lam
    E = (ht * g1).sum() + 0.25 * g_ * (Vt * g2).sum(); Nn = torch.trace(g1); St = S1 - Sc; return E - mu * Nn - T * St, E, Nn, St, g1, g2
def solve(x0, g_, mu, corr):
    x = x0.clone().requires_grad_(True); opt = torch.optim.LBFGS([x], lr=1.0, max_iter=4000, tolerance_grad=1e-12, tolerance_change=1e-16, history_size=60, line_search_fn="strong_wolfe")
    def closure():
        opt.zero_grad(); f = functional(x, g_, mu, corr)[0]; f.backward(); return f
    opt.step(closure); f = functional(x, g_, mu, corr); gr = torch.autograd.grad(f[0], x)[0]
    return x.detach(), [float(a) for a in f[:4]], f[4].detach().numpy(), f[5].detach().numpy(), float(gr.norm())
mu0 = None; rows = []
for g_ in GS:
    mu = brentq(lambda m: np.trace(exact(g_, m)[0] @ Nop) - Nbar, -6, 6, xtol=1e-13); rho, Om, Sx = exact(g_, mu); g1x, g2x = rdms(rho); lamx = g2x - wedge(g1x)
    Ex = float(np.trace(rho @ (H1 + g_ * HV))); x0 = pack(g1x, lamx)
    chk = functional(x0, g_, mu, True); assert abs(float(chk[1]) - Ex) < 1e-9, (float(chk[1]), Ex)
    dg = 1e-3; Oms = [exact(a, mu)[1] for a in (0.0, dg, 2 * dg)]; O1 = (-3 * Oms[0] + 4 * Oms[1] - Oms[2]) / (2 * dg); O2 = (Oms[0] - 2 * Oms[1] + Oms[2]) / dg ** 2; Opt2 = Oms[0] + g_ * O1 + 0.5 * g_ ** 2 * O2
    xh, fh, g1h, g2h, grh = solve(x0[:36], g_, mu, False); xb, fb, g1b, g2b, grb = solve(x0, g_, mu, True)
    occ = lambda g1: np.round(np.linalg.eigvalsh(g1)[::2], 4); nl = lambda g1, g2: np.linalg.norm(g2 - wedge(g1)) / 2; mind = lambda g2: np.linalg.eigvalsh(np.array([[g2[p, t, q, u] for (q, u) in pairs] for (p, t) in pairs])).min()
    print("g = %.2f  mu = %.5f   (optimiser |grad|: HF %.0e, B2 %.0e)" % (g_, mu, grh, grb))
    print("   exact: Omega %.6f  E %.6f  N %.5f  S %.5f  |lambda_2| %.4f  occ %s  min eig D %.4f ; S~_B2(exact state) %.5f" % (Om, Ex, Nbar, Sx, nl(g1x, g2x), occ(g1x), mind(g2x), float(chk[3])))
    print("   HF   : dOmega %+.6f  dE %+.6f  dN %+.5f  dS %+.5f" % (fh[0] - Om, fh[1] - Ex, fh[2] - Nbar, fh[3] - Sx), " occ", occ(g1h))
    print("   B2   : dOmega %+.6f  dE %+.6f  dN %+.5f  dS %+.5f  |lambda_2| %.4f  |dgamma_1| %.5f  |dlambda_2| %.5f  occ %s  min eig D %.4f" % (
        fb[0] - Om, fb[1] - Ex, fb[2] - Nbar, fb[3] - Sx, nl(g1b, g2b), np.linalg.norm(g1b - g1x), np.linalg.norm((g2b - wedge(g1b)) - lamx) / 2, occ(g1b), mind(g2b)))
    print("   PT2 (bare h, same mu): dOmega %+.6f" % (Opt2 - Om), flush=True); rows.append((g_, fh[0] - Om, fb[0] - Om, fb[1] - Ex, fb[2] - Nbar, np.linalg.norm(g1b - g1x), np.linalg.norm((g2b - wedge(g1b)) - lamx) / 2, Opt2 - Om))
rows = np.array(rows); k = rows[:, 0] > 0; lg = np.log(rows[k, 0])
print("\nlog-log slopes versus g (all g > 0 / the three smallest g):")
for nm, c in (("HF dOmega", 1), ("B2 dOmega", 2), ("B2 dE", 3), ("B2 dN", 4), ("B2 |dgamma_1|", 5), ("B2 |dlambda_2|", 6), ("PT2 dOmega", 7)):
    y = np.log(np.abs(rows[k, c]) + 1e-300); print("   %-16s %.2f / %.2f" % (nm, np.polyfit(lg, y, 1)[0], np.polyfit(lg[:3], y[:3], 1)[0]))
