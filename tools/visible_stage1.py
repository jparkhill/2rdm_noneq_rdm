#!/usr/bin/env python3
r"""Stage 1 of the visible-cumulant programme: how much of gamma_k does the rank-(k-1) equation SEE, and does the
visible space close under the rank-k generator?   H4 trapezoid, STO-3G, M = 8, N = 4, FCI Gibbs state kT = 0.5.

DEFINITIONS (no approximation is tested here; this is linear algebra on exact objects)
  gamma_k[p1..pk; q1..qk] = <a+_p1..a+_pk a_qk..a_q1>.
  Exact hierarchy:  d gamma_{k-1}/dt = Drift_{k-1}[h, V; gamma_{k-1}] + C_k[gamma_k].
  C_k = the LINEAR map gamma_k -> (its contribution to d gamma_{k-1}/dt): the gamma_k terms of the Wick list
        qdiss.eom.wick.terms(k-1)  (C_3 from terms(2): 4 terms; C_4 from terms(3): 12 terms), each 1/4 V contracted
        with gamma_k over three indices.
  SPACES. All maps are taken on Hermitian tensors antisymmetric in the upper and in the lower index set, packed
  on sorted index tuples: gamma_k <-> Hermitian C(M,k) x C(M,k) matrix, a REAL vector space of dimension C(M,k)^2
  (28^2 = 784 for k = 2, 56^2 = 3136 for k = 3, 70^2 = 4900 for k = 4).  Coordinates: diagonal, sqrt2 Re, sqrt2 Im of
  the upper triangle (orthonormal for the packed Frobenius inner product), so adjoints are transposes.
  VISIBLE SPACE of rank k:  Vis_k = range(C_k^T), the part of gamma_k the lower equation can see; dim = rank(C_k).
  KRYLOV SPACE:  K_n = span{ (L^T)^j C_k^T : j = 0..n },  L the generator of gamma_k (below).  If dim K_n saturates
  well below the full dimension, finitely many "visible" variables carry the exact lower-rank dynamics.
  GENERATORS L
    k = 4 :  N = 4, so gamma_5 = 0 and the N-electron density matrix rho (70 x 70) <-> packed gamma_4 is a linear
             bijection T (built numerically, checked invertible).  L_4 = T (-i[H, .]) T^-1 : EXACT generator.
    k = 3 :  (a) J_3 = Jacobian of the closed rank-3 flow (lambda_4 = 0; tools/rank3_flow.py rate_herm) at the Gibbs
                 gamma_3; the flow is a quartic polynomial in gamma_3, so a 5-point stencil is exact up to round-off.
             (b) D_3 = the bare rank-3 drift (the exact, state-independent gamma_3 -> d gamma_3/dt part).
  Rank / dimension tolerance: singular values > 1e-8 x largest (stated with every number; a second tolerance 1e-5
  is printed to show the count is not tolerance-borderline).
usage: tools/visible_stage1.py     -> results/visible_stage1_H4.log (stdout), results/visible_stage1_H4.json"""
import sys, json
src = open("tools/sumrules.py").read().split("\nw = np.exp(")[0]
exec(src)
from rank3_flow import wick_compiled, Path

P4 = rb.Packer(M, 4)
w = np.exp(-(es - es[0]) / 0.5); w /= w.sum(); rhoG = (Ue * w) @ Ue.conj().T
out = {"M": M, "N": N}

# ---------------------------------------------------------------- C_3 : packed gamma_3 (3136) -> packed gamma_2 rate (784)
sh = {"V": (M,) * 4, ("G", 3): (M,) * 6}
c3_terms = [(c, Path(e, [sh[k] for k in ks])) for c, e, ks in wick_compiled(2) if ("G", 3) in ks]
print("C_3: %d Wick terms contain gamma_3 (rank-2 list)" % len(c3_terms))
def C3(g3):
    tot = 0
    for c, P in c3_terms: tot = tot + c * P(F3.V, g3)
    return tot
def C4(g4):
    U = torch.einsum("rtpu,rtvxquwy->pvxqwy", F3.V, g4); L = torch.einsum("qtsu,ptvxsuwy->pvxqwy", F3.V, g4)
    return F3.coll_pref * F3.antisym_cores(U, L)
def matrix_of(f, Pin, Pout):
    A = np.zeros((Pout.nv, Pin.nv))
    for i in range(Pin.nv):
        e = np.zeros(Pin.nv); e[i] = 1.0
        A[:, i] = Pout.hv(Pout.pack(f(Pin.unpack(T(Pin.hm(e))))).cpu().numpy())
    return A
t0 = time.time(); C3m = matrix_of(C3, P3, P2); print("C_3 matrix %s built in %.0fs" % (C3m.shape, time.time() - t0), flush=True)
# check C_3 against the full Wick rank-2 rate at an exact state
G = rdms(rhoG, (1, 2, 3, 4))
chk = nrm(C3(G[3]) - (F3.rate2(G[2], G[3]) - F3.rate2(G[2], 0 * G[3]))) / nrm(C3(G[3]))
print("check: C_3[gamma_3] vs (Wick_2(g2,g3) - Wick_2(g2,0)) at Gibbs: %.1e ; matrix vs function %.1e"
      % (chk, np.linalg.norm(C3m @ P3.hv(P3.pack(G[3]).cpu().numpy()) - P2.hv(P2.pack(C3(G[3])).cpu().numpy()))))
t0 = time.time(); C4m = matrix_of(C4, P4, P3); print("C_4 matrix %s built in %.0fs" % (C4m.shape, time.time() - t0), flush=True)
chk = nrm(C4(G[4]) - (F3.rate_wick({("G", 3): G[3], ("G", 4): G[4]}) - F3.drift_rate(G[3]))) / nrm(C4(G[4]))
print("check: C_4[gamma_4] (core form) vs Wick_3 collision at Gibbs: %.1e" % chk)

def rank_of(A, name):
    s = np.linalg.svd(A, compute_uv=False)
    r8, r5 = int((s > 1e-8 * s[0]).sum()), int((s > 1e-5 * s[0]).sum())
    print("rank(%s) = %d at tol 1e-8 (%d at 1e-5) of min(shape) %d ; singular values: max %.3e, smallest kept %.3e, largest dropped %.3e"
          % (name, r8, r5, min(A.shape), s[0], s[r8 - 1], s[r8] if r8 < len(s) else 0.0), flush=True)
    return r8, r5, s
r3_8, r3_5, s3 = rank_of(C3m, "C_3"); r4_8, r4_5, s4 = rank_of(C4m, "C_4")
out["rank_C3"] = r3_8; out["rank_C4"] = r4_8; out["dim_g2"], out["dim_g3"], out["dim_g4"] = P2.nv, P3.nv, P4.nv
out["rank_C3_tol1e-5"] = r3_5; out["rank_C4_tol1e-5"] = r4_5
out["sv_C3_quantiles"] = [float(x) for x in np.quantile(s3[:r3_8], [0, .1, .5, .9, 1])]
out["sv_C4_quantiles"] = [float(x) for x in np.quantile(s4[:r4_8], [0, .1, .5, .9, 1])]
# what the rank deficit of C_3 is: output directions never driven by gamma_3
print("C_3: %d of %d output (gamma_2-rate) directions are never driven by any gamma_3; rank/dim(gamma_3) = %.3f"
      % (P2.nv - r3_8, P2.nv, r3_8 / P3.nv))
print("C_4: %d of %d output (gamma_3-rate) directions are never driven by any gamma_4; rank/dim(gamma_4) = %.3f"
      % (P3.nv - r4_8, P3.nv, r4_8 / P4.nv))

# ---------------------------------------------------------------- generators
# k = 4: rho <-> packed gamma_4
nD = len(dets); iuD = np.triu_indices(nD, 1)
def hmD(v):
    Y = np.zeros((nD, nD), dtype=complex); Y[np.diag_indices(nD)] = v[:nD]
    z = (v[nD:nD + len(iuD[0])] + 1j * v[nD + len(iuD[0]):]) / np.sqrt(2); Y[iuD] = z; Y.T[iuD] = z.conj(); return Y
def hvD(Y): return np.concatenate([np.real(np.diag(Y)), np.sqrt(2) * Y[iuD].real, np.sqrt(2) * Y[iuD].imag])
t0 = time.time(); Tm = np.zeros((P4.nv, nD * nD)); Lr = np.zeros((nD * nD, nD * nD))
for i in range(nD * nD):
    e = np.zeros(nD * nD); e[i] = 1.0; r = hmD(e)
    Tm[:, i] = P4.hv(P4.pack(rdms(r, (4,))[4]).cpu().numpy()); Lr[:, i] = hvD(-1j * (Hs @ r - r @ Hs))
sT = np.linalg.svd(Tm, compute_uv=False)
print("rho <-> packed gamma_4 map T: %s, singular values in [%.3e, %.3e] (bijection), built in %.0fs" % (Tm.shape, sT[-1], sT[0], time.time() - t0), flush=True)
L4 = Tm @ Lr @ np.linalg.inv(Tm)
g4v = P4.hv(P4.pack(G[4]).cpu().numpy())
print("check: L_4 gamma_4(Gibbs) = %.1e (stationary) ; L_4 antisymmetric part / norm: |L+L^T|/|L| = %.1e" % (np.linalg.norm(L4 @ g4v), np.linalg.norm(L4 + L4.T) / np.linalg.norm(L4)))
# k = 3 (a): Jacobian of the closed lambda_4 = 0 flow at the Gibbs gamma_3 (5-point stencil, exact for a quartic)
g3G = G[3]; hstep = 0.05; t0 = time.time(); J3 = np.zeros((P3.nv, P3.nv))
fr = lambda g: P3.hv(P3.pack(F3.rate_herm(g)).cpu().numpy())
for i in range(P3.nv):
    e = np.zeros(P3.nv); e[i] = 1.0; d = P3.unpack(T(P3.hm(e)))
    J3[:, i] = (8 * (fr(g3G + hstep * d) - fr(g3G - hstep * d)) - (fr(g3G + 2 * hstep * d) - fr(g3G - 2 * hstep * d))) / (12 * hstep)
print("J_3 (closed rank-3 flow, lambda_4=0, linearised at Gibbs) built in %.0fs" % (time.time() - t0), flush=True)
# stencil check: a second step size must agree to round-off
i = 1234; e = np.zeros(P3.nv); e[i] = 1.0; d = P3.unpack(T(P3.hm(e))); h2 = 0.02
col = (8 * (fr(g3G + h2 * d) - fr(g3G - h2 * d)) - (fr(g3G + 2 * h2 * d) - fr(g3G - 2 * h2 * d))) / (12 * h2)
print("check: J_3 column at two stencil steps agree to %.1e (|col| %.2e)" % (np.linalg.norm(col - J3[:, i]), np.linalg.norm(col)))
# k = 3 (b): bare drift
D3m = matrix_of(lambda g: F3.drift_core(g, hermitian=True), P3, P3)
print("D_3 (bare drift) built; |J_3 - D_3|/|D_3| = %.3f ; |D_3 + D_3^T|/|D_3| = %.1e (D_3 = i[K_3, .] is antisymmetric)"
      % (np.linalg.norm(J3 - D3m) / np.linalg.norm(D3m), np.linalg.norm(D3m + D3m.T) / np.linalg.norm(D3m)), flush=True)

# ---------------------------------------------------------------- Krylov dimension
def krylov(Cmat, L, name, tol=1e-8, nit=8):
    """dim span{(L^T)^j C^T, j=0..n}. New directions: residual of L^T Q_new after projecting out the current basis,
    kept when its singular value exceeds tol x (largest singular value of the block before projection)."""
    U, s, Vt = np.linalg.svd(Cmat, full_matrices=False); r = int((s > tol * s[0]).sum())
    Q = Vt[:r].T.copy(); new = Q; dims = [r]; full = Cmat.shape[1]
    for it in range(nit):
        B = L.T @ new; sc = np.linalg.svd(B, compute_uv=False)[0]
        for _ in range(2): B = B - Q @ (Q.T @ B)
        Ub, sb, _ = np.linalg.svd(B, full_matrices=False); k = int((sb > tol * sc).sum())
        new = Ub[:, :k]
        if k: Q = np.concatenate([Q, new], axis=1)
        dims.append(Q.shape[1])
        if k == 0: break
    print("Krylov dimension of range(C^T) under %-46s: %s  (full space %d)" % (name, dims, full), flush=True)
    return dims
out["krylov"] = {}
out["krylov"]["k=3, J_3 (closed rank-3 flow, lambda_4=0, linearised at Gibbs)"] = krylov(C3m, J3, "J_3 = closed rank-3 flow linearised at Gibbs")
out["krylov"]["k=3, D_3 (bare exact drift)"] = krylov(C3m, D3m, "D_3 = bare rank-3 drift")
out["krylov"]["k=4, L_4 = exact -i[H,.] (gamma_5 = 0 at N = 4)"] = krylov(C4m, L4, "L_4 = exact generator -i[H, .]")
# for k=4 the exact generator has invariants (the commutant of H): the saturation dimension is bounded by full - dim(commutant-like kernel seen)
evH = np.linalg.eigvalsh(Hs); ndeg = sum(int(np.sum(np.abs(evH - e) < 1e-9)) for e in evH)
print("k=4: dim ker(-i[H,.]) = sum of squared degeneracies = %d (stationary operators; they are never reached unless already visible)" % ndeg)
out["dim_ker_L4"] = int(ndeg)

# ---------------------------------------------------------------- how much of the exact cumulants is visible
P_vis3 = np.linalg.svd(C3m, full_matrices=False)[2][:r3_8]          # orthonormal rows spanning Vis_3
P_vis4 = np.linalg.svd(C4m, full_matrices=False)[2][:r4_8]
Uk = sla.expm(-1j * 0.3 * Mu)
rows = []
for sname, rho in (("ground", np.outer(Ue[:, 0], Ue[:, 0].conj())), ("Gibbs kT=0.5", rhoG)):
    for kick, r in (("", rho), ("kicked ", Uk @ rho @ Uk.conj().T)):
        Gs = rdms(r, (1, 2, 3, 4)); g1, g2, tab = F3.lower(Gs[3]); l3 = tab[("L", 3)]; l4 = Gs[4] - F3.sep4(tab)
        v3 = P3.hv(P3.pack(l3).cpu().numpy()); v4 = P4.hv(P4.pack(l4).cpu().numpy())
        f3 = np.linalg.norm(P_vis3 @ v3) ** 2 / np.linalg.norm(v3) ** 2; f4 = np.linalg.norm(P_vis4 @ v4) ** 2 / np.linalg.norm(v4) ** 2
        rows.append((kick + sname, np.linalg.norm(v3), f3, np.linalg.norm(v4), f4))
        print("%-22s |lambda_3|_packed %.4f, visible norm^2 fraction %.4f ; |lambda_4|_packed %.4f, visible norm^2 fraction %.4f" % rows[-1])
out["visible_fraction"] = [dict(state=a, l3_norm=b, l3_visible_frac=c, l4_norm=d, l4_visible_frac=e) for a, b, c, d, e in rows]
np.savez("results/visible_stage1_H4.npz", C3m=C3m, s3=s3, s4=s4)
json.dump(out, open("results/visible_stage1_H4.json", "w"), indent=1)
print("done")
