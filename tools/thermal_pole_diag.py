#!/usr/bin/env python3
"""Where do the closure's thermal poles differ from exact?  Run from the repo root.

EXACT: sticks of <mu_x>(t) for the kicked reference rho under H alone (bath eta=5e-4 only broadens):
   mu(t) = sum_{mn} mu_nm (rho_k)_mn exp(-i (E_m-E_n) t),  rho_k = U rho U^dag, U = exp(-i 0.3 mu_x).
CLOSURE: Jacobian of the extended (X, delta) flow F0 + delta + D2 (barrier on, eta=5e-4) at the stored closure
   fixed point, by central differences in a real Hermitian basis; modes lambda_i = -gamma_i - i w_i; dipole
   strength of mode i = (m . r_i)(l_i . dx0), dx0 = linearised kick, m = dipole readout. Biorthogonal.
"""
import os, sys, time
os.environ.setdefault("BATH_ETA", "5e-4")
import numpy as np, scipy.linalg as sla, torch
sys.path.insert(0, "."); sys.path.insert(0, "tools")
import commutator_structure as cs
from commutator_k3 import pair_k2
from thermalize import Thermal, up, dev, C
from bath_rank2 import sector_op_general
from bath_contract import rdm_of_rho
from molecular_2rdm import build_H_sector, molecule, sector
import bath_reference as br

OUT = sys.argv[1]
kT = 0.5
atom, N, spin = cs.H4
mol, mf, M, h, V, enuc = molecule(atom, "sto-3g", 0, spin); dets = sector(M, N)
Hs = build_H_sector(h, V, M, dets); es, Ue = np.linalg.eigh(Hs)
rng = np.random.default_rng(3)
A1 = [cs.dipole(mol, mf, M)]
for _ in range(3):
    B = rng.normal(size=(M, M)); A1.append((0.5 * (B + B.T) / np.sqrt(M)).astype(complex))
mu1 = A1[0]
Mu = sector_op_general(mu1, M, dets)
# spin operators (spin-orbital 2p = alpha, 2p+1 = beta)
sp = np.zeros((M, M), dtype=complex); sz = np.zeros((M, M), dtype=complex)
for p in range(M // 2):
    sp[2 * p, 2 * p + 1] = 1.0; sz[2 * p, 2 * p] = 0.5; sz[2 * p + 1, 2 * p + 1] = -0.5
Sp = sector_op_general(sp, M, dets); Sz = sector_op_general(sz, M, dets)
S2 = Sp.conj().T @ Sp + Sz @ Sz + Sz
s2 = np.real(np.einsum("ik,ij,jk->k", Ue.conj(), S2, Ue)); Sq = 0.5 * (-1 + np.sqrt(1 + 4 * np.clip(s2, 0, None)))
print("bath eta = %g" % br.ETA)
print("sector dim %d; S values of eigenstates: %s" % (len(dets), dict(zip(*np.unique(np.round(Sq, 3), return_counts=True)))))
w = np.exp(-(es - es[0]) / kT); w /= w.sum()
print("Gibbs kT=0.5: ground-state weight %.3f; weight by S: %s" % (w[0], {float(s): round(float(w[np.abs(Sq - s) < 1e-3].sum()), 3) for s in (0, 1, 2)}))

# ---------------- exact sticks
rho_fp = np.load("results/thermal_rho_fixedpoint_kT0.50.npy")
Uk = sla.expm(-1j * 0.3 * Mu)
def sticks(rho, eps=None):
    rk = Uk @ rho @ Uk.conj().T
    re = Ue.conj().T @ rk @ Ue; me = Ue.conj().T @ Mu @ Ue
    out = {}
    for m in range(len(es)):
        for n in range(len(es)):
            om = es[m] - es[n]
            if om < 1e-6: continue
            key = round(om, 5)
            c = me[n, m] * re[m, n]
            d = out.setdefault(key, [0j, []]); d[0] += c
            if abs(c) > 1e-4: d[1].append((abs(c), n, m))
    L = sorted(((2 * abs(v[0]), k, sorted(v[1], reverse=True)) for k, v in out.items()), reverse=True)
    return L
ex = sticks(rho_fp)
print("\n=== EXACT sticks (kicked exact-within-A3 fixed point, H only): amplitude, omega, leading |n> -> |m> (E_n-E_0, S_n ; E_m-E_0, S_m)")
tot = sum(a for a, _, _ in ex)
for a, om, pr in ex[:22]:
    lab = "; ".join("%d->%d (%.3f S=%.0f ; %.3f S=%.0f)" % (n, m, es[n] - es[0], Sq[n], es[m] - es[0], Sq[m]) for _, n, m in pr[:2])
    print("  %.4f  w=%.4f   %s" % (a, om, lab))
print("  number of sticks with amplitude > 1%% of the largest: %d ; > 0.1%%: %d" % (sum(a > 0.01 * ex[0][0] for a, _, _ in ex), sum(a > 0.001 * ex[0][0] for a, _, _ in ex)))
gs = sum(a for a, om, pr in ex if pr and pr[0][1] == 0)
print("  share of total stick amplitude from transitions out of the ground state: %.3f" % (gs / tot))

# ---------------- peaks of the stored nonlinear traces
tr = np.load("results/thermal_spectra_kT0.50_eta5e-4.npy", allow_pickle=True).item()
def peaks(x, k=14):
    n = len(x); y = (x - x.mean()) * np.hanning(n)
    F = np.abs(np.fft.rfft(y, n=32 * n)) * 0.5; om = 2 * np.pi * np.fft.rfftfreq(32 * n, d=0.5)
    i = np.where((F[1:-1] > F[:-2]) & (F[1:-1] > F[2:]) & (om[1:-1] > 0.03))[0] + 1
    i = i[np.argsort(-F[i])][:k]
    return [(om[j], F[j]) for j in i]
print("\n=== peaks of stored 48 fs traces (Hann, resolution ~0.006 Ha): omega(height)")
for name, x in tr.items():
    print("  %-42s %s" % (name[:42], "  ".join("%.3f(%.2f)" % p for p in peaks(x))))

# ---------------- closure Jacobian at its fixed point
fpz = np.load("results/thermal_fixedpoint_kT0.50.npz"); g2_cl, delta_cl = fpz["g2"], fpz["delta"]
base = type("B", (), {})(); base.h, base.V, base.M, base.N, base.P = h, V, M, N, cs.pairs(M); base.nP = len(base.P)
base.gradE = pair_k2(h, 0 * V, M) / (2 * (N - 1)) + pair_k2(0 * h, V, M) / 2
base.B = np.zeros((1, base.nP, base.nP)); base.QB = base.GB = np.zeros((1, 1, 1)); base.Cpinv = np.zeros((1, 1)); base.Z = np.zeros((1, 1)); base.n2 = 1
th = Thermal(base, A1, kT, 0.5, 1e4, 1e-3)
nP = base.nP; n2 = nP * nP
iu = np.triu_indices(nP, 1)
def hv(Xm):       # Hermitian nP x nP -> n2 real, orthonormal
    Xm = 0.5 * (Xm + Xm.conj().T)
    return np.concatenate([np.real(np.diag(Xm)), np.sqrt(2) * Xm[iu].real, np.sqrt(2) * Xm[iu].imag])
def hm(v):
    Xm = np.zeros((nP, nP), dtype=complex); Xm[np.diag_indices(nP)] = v[:nP]
    k = len(iu[0]); z = (v[nP:nP + k] + 1j * v[nP + k:]) / np.sqrt(2); Xm[iu] = z; Xm.T[iu] = z.conj(); return Xm
def Fext(y):
    g2 = th.from_mat2(up(hm(y[:n2]))); d = up(hm(y[n2:]))
    a, b = th.rhs(g2, d)
    return np.concatenate([hv(th.to_mat2(a).cpu().numpy()), hv(b.cpu().numpy())])
X0 = th.to_mat2(up(g2_cl)).cpu().numpy(); y0 = np.concatenate([hv(X0), hv(delta_cl)])
assert np.abs(th.from_mat2(up(hm(y0[:n2]))).cpu().numpy() - g2_cl).max() < 1e-10, "coordinate round trip"
f0 = Fext(y0); print("\n=== closure at stored fixed point (eta=%g): |rate X| = %.2e, |rate delta| = %.2e, |delta| = %.4f" % (br.ETA, np.linalg.norm(f0[:n2]), np.linalg.norm(f0[n2:]), np.linalg.norm(delta_cl)))
t0 = time.time(); J = np.zeros((2 * n2, 2 * n2)); e = 1e-5
for k in range(2 * n2):
    d = np.zeros(2 * n2); d[k] = e
    J[:, k] = (Fext(y0 + d) - Fext(y0 - d)) / (2 * e)
print("Jacobian %s in %.0fs" % (J.shape, time.time() - t0))
np.save(OUT + "/J_thermal_ext.npy", J)
lam, R = np.linalg.eig(J); Linv = np.linalg.inv(R)
print("cond(R) = %.1e ; max Re(lambda) = %.3e ; modes with Re > 1e-6: %d" % (np.linalg.cond(R), lam.real.max(), (lam.real > 1e-6).sum()))
# readout and linearised kick
def g1_of(Xm):
    g2 = th.from_mat2(up(Xm)); return th.g1_of(g2).cpu().numpy()
mvec = np.zeros(2 * n2)
for k in range(n2):
    d = np.zeros(n2); d[k] = 1.0; mvec[k] = np.einsum("pq,pq", mu1, g1_of(hm(d))).real
eps = 1e-4; u = sla.expm(-1j * eps * mu1)
g2k = np.einsum("pa,vb,abcd,qc,wd->pvqw", u.conj(), u.conj(), g2_cl, u, u)
dx0 = np.concatenate([hv(th.to_mat2(up(g2k)).cpu().numpy()) - y0[:n2], np.zeros(n2)]) / eps
stren = (mvec @ R) * (Linv @ dx0)          # mu(t) = sum_i stren_i exp(lam_i t), per unit kick
xw = np.linalg.norm(R[:n2], axis=0) / np.linalg.norm(R, axis=0)
order = np.argsort(-np.abs(stren))
print("\n=== CLOSURE linear-response lines (per unit kick; x 0.3 to compare with sticks): 2|strength|*0.3, omega, damping, X-weight of mode")
seen = []
for i in order:
    if lam[i].imag <= 1e-6: continue
    print("  %.4f  w=%.4f  -Re=%.2e  Xw=%.2f" % (2 * abs(stren[i]) * 0.3, lam[i].imag, -lam[i].real, xw[i])); seen.append(i)
    if len(seen) >= 22: break
np.savez(OUT + "/thermal_pole_diag.npz", lam=lam, stren=stren, xw=xw, es=es, Sq=Sq,
         ex_amp=np.array([a for a, _, _ in ex]), ex_om=np.array([o for _, o, _ in ex]))

# ---------------- where does the closure put each strong exact transition?
print("\n=== strong exact lines: two-body transition density projected biorthogonally on closure modes")
print("    exact w | closure w of max-weight mode, weight share | weight-averaged closure w | share within 0.02 Ha of exact")
re_fp = Ue.conj().T @ rho_fp @ Ue
for a, om, pr in ex[:12]:
    # perturbation of rho carried by this line: sum over the degenerate (n,m) of the kick-induced coherence
    dr = np.zeros_like(rho_fp)
    rk = Ue.conj().T @ (Uk @ rho_fp @ Uk.conj().T) @ Ue
    for m in range(len(es)):
        for n in range(len(es)):
            if abs((es[m] - es[n]) - om) < 2e-5: dr[m, n] = rk[m, n]
    drs = Ue @ dr @ Ue.conj().T
    wts = np.zeros(len(lam))
    for part in (drs + drs.conj().T, 1j * (drs - drs.conj().T)):
        t2 = rdm_of_rho(part, dets, M, 2)
        tv = np.concatenate([hv(th.to_mat2(up(t2)).cpu().numpy()), np.zeros(n2)])
        wts += np.abs(Linv @ tv) ** 2
    pos = lam.imag > 1e-6; wp = wts * pos; wp /= wp.sum()
    i = np.argmax(wp)
    print("    %.4f (amp %.3f) | %.4f  %.2f | %.4f | %.2f" % (om, a, lam[i].imag, wp[i], (wp * lam.imag).sum(), wp[np.abs(lam.imag - om) < 0.02].sum()))
