#!/usr/bin/env python3
"""Rank-2 kicked-thermal run repeated from TRUE weak-bath fixed points (results/thermal_fixedpoints_annealed_kT0.50.npz,
made by tools/anneal_fixedpoints.py: eta stepped 0.05 -> 5e-4, Newton with tr X fixed; exact rho by self-consistent
Liouvillian null vector).  Equation: d/dt X = F0 + delta + D2 (lambda_3 = 0; barrier kappa_neg=1e4, eps=1e-3, tau=0.5),
state (X, delta).  Reference: exact rho under -i[H,.] + Davies-in-f (exact-within-A3).  H4 M=8 N=4, kT=0.5,
kick exp(-i 0.3 mu_x) applied to rho / as the exact one-body rotation of gamma_2 (and of delta).
usage: BATH_ETA=5e-4 thermal_annealed_rank2.py T_END DT"""
import os, sys, time
os.environ.setdefault("BATH_ETA", "5e-4")
import numpy as np, scipy.linalg as sla, torch
sys.path.insert(0, "."); sys.path.insert(0, "tools")
import commutator_structure as cs
from commutator_k3 import pair_k2
from thermalize import Thermal, up, dev, C
from bath_rank2 import davies_onebody, sector_op_general
from molecular_2rdm import build_H_sector, molecule, sector
import bath_reference as br
T_END, DT = float(sys.argv[1]), float(sys.argv[2]); kT = 0.5; eta = br.ETA
atom, N, spin = cs.H4
mol, mf, M, h, V, enuc = molecule(atom, "sto-3g", 0, spin); dets = sector(M, N); n = len(dets)
Hs = build_H_sector(h, V, M, dets)
rng = np.random.default_rng(3); A1 = [cs.dipole(mol, mf, M)]
for _ in range(3):
    B = rng.normal(size=(M, M)); A1.append((0.5 * (B + B.T) / np.sqrt(M)).astype(complex))
mu1 = A1[0]
Epq = np.array([[sector_op_general(np.eye(M)[:, [p]] @ np.eye(M)[[q], :] + 0j, M, dets) for q in range(M)] for p in range(M)])
Mu = np.einsum("pq,pqij->ij", mu1, Epq); Epq_t = up(Epq).reshape(M * M, n, n); Hs_t = up(Hs); V_t = up(V); h_t = up(h); Mu_t = up(Mu)
def ref_rhs(r):
    g1r = torch.einsum("kij,ji->k", Epq_t, r).reshape(M, M)
    f = (h_t + torch.einsum("prqs,rs->pq", V_t, g1r)).cpu().numpy()
    jumps, _ = davies_onebody(f, A1, kT, M)
    ls = up(np.array([l for g, l, wv in jumps])).reshape(len(jumps), M * M); gs = torch.as_tensor(np.array([g for g, l, wv in jumps]), device=dev)
    L = torch.einsum("jk,kab->jab", ls, Epq_t); Ld = L.conj().transpose(1, 2)
    LdL = torch.einsum("j,jab,jbc->ac", gs.to(C), Ld, L); jump = torch.einsum("j,jab,bc,jcd->ad", gs.to(C), L, r, Ld)
    return -1j * (Hs_t @ r - r @ Hs_t) + jump - 0.5 * (LdL @ r + r @ LdL)
rk4 = lambda f, y, dt: (lambda k1: (lambda k2: (lambda k3: y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + f(y + dt * k3)))(f(y + .5 * dt * k2)))(f(y + .5 * dt * k1)))(f(y))
fp = np.load("results/thermal_fixedpoints_annealed_kT0.50.npz"); key = "%g" % eta
rho_fp, y = fp["rho_" + key], fp["y_" + key]
base = type("B", (), {})(); base.h, base.V, base.M, base.N, base.P = h, V, M, N, cs.pairs(M); base.nP = len(base.P)
base.gradE = pair_k2(h, 0 * V, M) / (2 * (N - 1)) + pair_k2(0 * h, V, M) / 2
base.B = np.zeros((1, base.nP, base.nP)); base.QB = base.GB = np.zeros((1, 1, 1)); base.Cpinv = np.zeros((1, 1)); base.Z = np.zeros((1, 1)); base.n2 = 1
th = Thermal(base, A1, kT, 0.5, 1e4, 1e-3); nP = base.nP; n2 = nP * nP; iu = np.triu_indices(nP, 1)
def hm(v):
    Xm = np.zeros((nP, nP), dtype=complex); Xm[np.diag_indices(nP)] = v[:nP]
    k = len(iu[0]); z = (v[nP:nP + k] + 1j * v[nP + k:]) / np.sqrt(2); Xm[iu] = z; Xm.T[iu] = z.conj(); return Xm
g2 = th.from_mat2(up(hm(y[:n2]))); delta = up(hm(y[n2:]))
a, b = th.rhs(g2, delta); print("eta=%g | closure fixed point: |rate X| %.1e |rate delta| %.1e ; exact: |L rho| %.1e" % (eta, float(torch.linalg.norm(th.to_mat2(a))), float(torch.linalg.norm(b)), float(torch.linalg.norm(ref_rhs(up(rho_fp))))), flush=True)
Uk = up(sla.expm(-1j * 0.3 * Mu)); u = up(sla.expm(-1j * 0.3 * mu1))
rot = lambda g: torch.einsum("pa,vb,abcd,qc,wd->pvqw", u.conj(), u.conj(), g, u, u)
g2 = rot(g2); delta = th.to_mat2(rot(th.from_mat2(delta)))
out = "results/thermal_annealed_rank2_kT0.50_eta%s.npz" % key; res = {"t": np.arange(int(round(T_END / 0.5)) + 1) * 0.5}
# exact
t0 = time.time(); r = Uk @ up(rho_fp) @ Uk.conj().T; DTR = 0.05; nr = int(round(T_END / DTR)); mu = []
for k in range(nr + 1):
    if k % 10 == 0: mu.append(float(torch.real(torch.trace(Mu_t @ r))))
    if k < nr: r = rk4(ref_rhs, r, DTR)
res["mu_exact"] = np.array(mu); np.savez(out, **res); print("exact done %.0fs, mu range [%.4f, %.4f]" % (time.time() - t0, min(mu), max(mu)), flush=True)
# closure
t0 = time.time(); ns = int(round(T_END / DT)); no = int(round(0.5 / DT)); mu = []; mins = []
f = lambda y_: th.rhs(*y_)
for k in range(ns + 1):
    if k % no == 0:
        g2n = g2.cpu().numpy(); mu.append(np.einsum("pq,pq", mu1, np.einsum("pvqv->pq", g2n) / (N - 1)).real)
        D, Q, G = th.cones(th.g1_of(g2), g2); mins.append([float(torch.linalg.eigvalsh(0.5 * (P + P.conj().T)).min()) for P in (D, Q, G)])
        if not np.isfinite(mu[-1]): print("DIVERGED at t=%.1f" % (k * DT)); break
        if k % (200 * no) == 0:
            res["mu_closure"] = np.array(mu); res["mins"] = np.array(mins); np.savez(out, **res)
            print("  t=%7.1f mu %.5f min eig D/Q/G %.2e %.2e %.2e |delta| %.4f (%.0fs)" % (k * DT, mu[-1], *mins[-1], float(torch.linalg.norm(delta)), time.time() - t0), flush=True)
    if k < ns:
        k1 = f((g2, delta)); k2 = f((g2 + .5 * DT * k1[0], delta + .5 * DT * k1[1])); k3 = f((g2 + .5 * DT * k2[0], delta + .5 * DT * k2[1])); k4 = f((g2 + DT * k3[0], delta + DT * k3[1]))
        g2 = g2 + DT / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); delta = delta + DT / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        g2 = 0.5 * (g2 + g2.permute(2, 3, 0, 1).conj()); delta = 0.5 * (delta + delta.conj().T)
res["mu_closure"] = np.array(mu); res["mins"] = np.array(mins); np.savez(out, **res)
print("closure done %.0fs; min eig D/Q/G over run %s; saved %s" % (time.time() - t0, np.array(mins).min(0), out), flush=True)
