"""Missing cumulant RESPONSE per exact transition, at rank 2 (lambda_3 = 0) and rank 3 (lambda_4 = 0), same code path.
Closed rank-k flow: G_k(gamma_k) = Wick rank-k EOM with gamma_{k+1} = separable(gamma_1, lambda_2..lambda_k), lower
RDMs by contraction. For an exact line w with rho-perturbation parts A = dr + dr^dag, B = i(dr - dr^dag):
exact  d/dt t(A) = -w t(B),  d/dt t(B) = +w t(A)   (t = k-body density of the part).
missing fraction_k = |exact rate - DG_k . t| / (w |t|), DG_k by central differences along t."""
import os, sys, time
os.environ.setdefault("BATH_ETA", "5e-4")
S = sys.argv[1]; sys.argv = [sys.argv[0], S]
exec(open(S + "/thermal_pole_diag.py").read().split("# ---------------- peaks of the stored")[0])
from qdiss.symbolic import mkno
from qdiss.eom import wick, fullci
T = lambda a: torch.as_tensor(a, dtype=C, device=dev)
IDX = {3: (("p", "v", "x"), ("q", "w", "y")), 4: (("p", "v", "x", "z"), ("q", "w", "y", "u")), 2: (("p", "v"), ("q", "w"))}
def expansion(k):
    up_, lo_ = IDX[k]; out = "".join(up_) + "".join(lo_)
    return [(sg, ",".join("".join(u) + "".join(l) for n, r, u, l in f) + "->" + out, [(n, r) for n, r, u, l in f]) for sg, f in mkno.gamma_to_cumulants(up_, lo_)]
EXP = {k: expansion(k) for k in (2, 3, 4)}
def sep(k, tab):      # gamma_k without its own lambda_k
    tot = 0
    for sg, expr, keys in EXP[k]:
        if ("L", k) in keys: continue
        tot = tot + sg * torch.einsum(expr, *[tab[key] for key in keys])
    return tot
def contract(g, k):   # gamma_k -> gamma_{k-1}
    n = g.dim() // 2; a = "pvxz"[:n - 1]; b = "qwyu"[:n - 1]
    return torch.einsum(a + "s" + b + "s->" + a + b, g) / (N - k + 1)
EYE = np.eye(M, dtype=complex)
def flow(k, gk):      # closed rank-k rate, torch in / torch out
    gs = {k: gk}
    for j in range(k, 1, -1): gs[j - 1] = contract(gs[j], j)
    tab = {("G", 1): gs[1]}
    for j in range(2, k + 1): tab[("L", j)] = gs[j] - sep(j, tab)
    gs[k + 1] = sep(k + 1, tab)
    nt = {("D", 1): EYE}; nt.update({("G", j): gs[j].cpu().numpy() for j in gs})
    return T(wick.gamma_dot(k, h, V, nt, M))
def dens(rho, k): return T(rdm_of_rho(rho, dets, M, k))
nrm = lambda a: float(torch.linalg.norm(a))

# ---- validation
hf = np.zeros((len(dets),) * 2, dtype=complex); i0 = int(np.argmin(np.real(np.diag(Hs)))); hf[i0, i0] = 1.0
g = {k: dens(hf, k) for k in (1, 2, 3, 4)}
print("\ncontraction conventions (determinant): |Tr g4 - g3| %.1e  |Tr g3 - g2| %.1e  |Tr g2 - g1| %.1e" % (nrm(contract(g[4], 4) - g[3]), nrm(contract(g[3], 3) - g[2]), nrm(contract(g[2], 2) - g[1])))
tab = {("G", 1): g[1], ("L", 2): 0 * g[2], ("L", 3): 0 * g[3]}
print("separable forms at a determinant: |sep2 - g2| %.1e  |sep3 - g3| %.1e  |sep4 - g4| %.1e" % (nrm(sep(2, tab) - g[2]), nrm(sep(3, tab) - g[3]), nrm(sep(4, tab) - g[4])))
rk = Ue.conj().T @ (Uk @ rho_fp @ Uk.conj().T) @ Ue
def parts(om, r_e):
    dr = np.zeros_like(rho_fp)
    for m in range(len(es)):
        for n in range(len(es)):
            if abs((es[m] - es[n]) - om) < 2e-5: dr[m, n] = r_e[m, n]
    drs = Ue @ dr @ Ue.conj().T
    return drs + drs.conj().T, 1j * (drs - drs.conj().T)
A, B = parts(ex[0][1], rk); om = ex[0][1]
for k in (2, 3):
    nt = {("D", 1): EYE}; nt.update({("G", j): rdm_of_rho(A, dets, M, j) for j in range(1, k + 2)})
    t0 = time.time(); ra = wick.gamma_dot(k, h, V, nt, M); dt = time.time() - t0
    print("exact linear check rank %d (line %.4f): |Wick rate of t(A) + w t(B)| / (w|t|) = %.1e   (gamma_dot %.1fs)" % (k, om, np.linalg.norm(ra + om * rdm_of_rho(B, dets, M, k)) / (om * np.linalg.norm(rdm_of_rho(B, dets, M, k))), dt))

def missing(k, g0, A, B, om, e=1e-3):
    tA, tB = dens(A, k), dens(B, k); sc = np.sqrt(nrm(tA) ** 2 + nrm(tB) ** 2)
    d = lambda t: (flow(k, g0 + e * t / sc) - flow(k, g0 - e * t / sc)) * (sc / (2 * e))
    rA = -om * tB - d(tA); rB = om * tA - d(tB)
    out = [np.sqrt(nrm(rA) ** 2 + nrm(rB) ** 2) / (om * sc)]
    if k == 3:   # the same residual seen in gamma_2
        t2 = np.sqrt(nrm(contract(tA, 3)) ** 2 + nrm(contract(tB, 3)) ** 2)
        out.append(np.sqrt(nrm(contract(rA, 3)) ** 2 + nrm(contract(rB, 3)) ** 2) / (om * t2))
    return out

for tag, rho0, lines in (("THERMAL (exact-within-A3 fixed point)", rho_fp, [(a, o, pr, parts(o, rk)) for a, o, pr in ex[:14]]),):
    g0 = {k: dens(rho0, k) for k in (2, 3)}
    tab = {("G", 1): contract(g0[2], 2)}; l2 = g0[2] - sep(2, tab); tab[("L", 2)] = l2; l3 = g0[3] - sep(3, tab); tab[("L", 3)] = l3
    l4 = dens(rho0, 4) - sep(4, tab)
    print("\n=== %s: |lambda_2| %.3f |lambda_3| %.3f |lambda_4| %.3f" % (tag, nrm(l2), nrm(l3), nrm(l4)))
    print("    line w  amp   | rank 2: missing | rank 3: missing (in gamma_3), (seen in gamma_2) | lower state S, E")
    acc = []
    for a, o, pr, (A, B) in lines:
        t0 = time.time(); m2 = missing(2, g0[2], A, B, o)[0]; m3 = missing(3, g0[3], A, B, o)
        n0 = pr[0][1]; acc.append((a, m2, m3[0], m3[1], es[n0] - es[0]))
        print("    %.4f %.4f |  %.3f  |  %.3f   %.3f  | S=%.0f E=%.3f   (%.0fs)" % (o, a, m2, m3[0], m3[1], Sq[n0], es[n0] - es[0], time.time() - t0), flush=True)
    acc = np.array(acc)
    for lab, msk in (("all", acc[:, 0] > 0), ("lower state E<0.6", acc[:, 4] < 0.6), ("lower state E>=0.6", acc[:, 4] >= 0.6)):
        wgt = acc[msk, 0] / acc[msk, 0].sum()
        print("    amplitude-weighted, %-18s rank 2 %.3f | rank 3 %.3f (gamma_3)  %.3f (gamma_2)" % (lab, wgt @ acc[msk, 1], wgt @ acc[msk, 2], wgt @ acc[msk, 3]))

# ---- pure ground state row
rho0 = np.outer(Ue[:, 0], Ue[:, 0].conj()); g0 = {k: dens(rho0, k) for k in (2, 3)}
me = Ue.conj().T @ Mu @ Ue
print("\n=== PURE ground state, strongest dipole lines 0->k")
for kk in [k for k in np.argsort(-np.abs(me[0])) if k != 0][:6]:
    o = es[kk] - es[0]; dr = np.zeros_like(rho_fp); dr[kk, 0] = 1.0; drs = Ue @ dr @ Ue.conj().T
    A, B = drs + drs.conj().T, 1j * (drs - drs.conj().T)
    m2 = missing(2, g0[2], A, B, o)[0]; m3 = missing(3, g0[3], A, B, o)
    print("    %.4f |mu| %.3f |  %.3f  |  %.3f   %.3f" % (o, abs(me[0, kk]), m2, m3[0], m3[1]), flush=True)
