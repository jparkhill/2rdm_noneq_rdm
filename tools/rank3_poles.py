"""Poles of the closed rank-3 flow (lambda_4 = 0, Hamiltonian only) linearised at the exact weak-bath thermal state,
next to rank 2 (lambda_3 = 0, same construction) and the exact sticks."""
import os, sys, time, itertools
S = sys.argv[1]; sys.argv = [sys.argv[0], S]
exec(open(S + "/rank3_response.py").read().split("# ---- validation")[0])
import rank3_flow as rf
F = rf.Rank3Flow(h, V, N)
rho = np.load(S + "/anneal_fixedpoints_tr.npz")["rho_0.0005"]
ex = sticks(rho)
def packer(k):
    Tr = list(itertools.combinations(range(M), k)); nT = len(Tr)
    idx = torch.zeros((M,) * k, dtype=torch.long, device=dev); sg = torch.zeros((M,) * k, dtype=C, device=dev)
    for I, t in enumerate(Tr):
        for perm in itertools.permutations(range(k)):
            s = np.linalg.det(np.eye(k)[list(perm)]); tt = tuple(t[i] for i in perm); idx[tt] = I; sg[tt] = s
    sel = torch.as_tensor(Tr, device=dev)
    def unpack(Y):   # nT x nT -> antisymmetric tensor
        return (sg.reshape(-1)[:, None] * Y[idx.reshape(-1)][:, idx.reshape(-1)] * sg.reshape(-1)[None, :]).reshape((M,) * (2 * k))
    def pack(g):
        g = g.reshape(M ** k, M ** k); flat = sum(sel[:, i] * M ** (k - 1 - i) for i in range(k)); return g[flat][:, flat]
    return nT, pack, unpack
def analyse(k, rate, label):
    nT, pack, unpack = packer(k); iu = np.triu_indices(nT, 1); nv = nT * nT
    def hv(Y):
        Y = 0.5 * (Y + Y.conj().T); return np.concatenate([np.real(np.diag(Y)), np.sqrt(2) * Y[iu].real, np.sqrt(2) * Y[iu].imag])
    def hm(v):
        Y = np.zeros((nT, nT), dtype=complex); Y[np.diag_indices(nT)] = v[:nT]; z = (v[nT:nT + len(iu[0])] + 1j * v[nT + len(iu[0]):]) / np.sqrt(2); Y[iu] = z; Y.T[iu] = z.conj(); return Y
    f = lambda v: hv(pack(rate(unpack(T(hm(v))))).cpu().numpy())
    g0 = dens(rho, k); x0 = hv(pack(g0).cpu().numpy())
    assert nrm(unpack(T(hm(x0))) - g0) < 1e-10
    t0 = time.time(); J = np.zeros((nv, nv)); e = 1e-5
    for i in range(nv):
        d = np.zeros(nv); d[i] = e; J[:, i] = (f(x0 + d) - f(x0 - d)) / (2 * e)
    lam, R = np.linalg.eig(J); Li = np.linalg.inv(R)
    def g1_of(v):
        g = unpack(T(hm(v)))
        for j in range(k, 1, -1): g = contract(g, j)
        return g.cpu().numpy()
    mvec = np.array([np.einsum("pq,pq", mu1, g1_of(np.eye(nv)[i])).real for i in range(nv)])
    eps = 1e-4; ue = T(sla.expm(-1j * eps * mu1)); kets = "pvx"[:k]; bras = "qwy"[:k]; a = "abc"[:k]; b = "def"[:k]
    expr = ",".join(kets[i] + a[i] for i in range(k)) + "," + a + b + "," + ",".join(bras[i] + b[i] for i in range(k)) + "->" + kets + bras
    gk = torch.einsum(expr, *([ue.conj()] * k), g0, *([ue] * k))
    dx0 = (hv(pack(gk).cpu().numpy()) - x0) / eps
    st = (mvec @ R) * (Li @ dx0); o = [i for i in np.argsort(-np.abs(st)) if lam[i].imag > 1e-6][:14]
    print("\n%s: dim %d, Jacobian %.0fs, |rate at this state| %.3e, max Re(lambda) %.2e, modes with Re > 1e-6: %d, cond(R) %.1e"
          % (label, nv, time.time() - t0, np.linalg.norm(f(x0)), lam.real.max(), (lam.real > 1e-6).sum(), np.linalg.cond(R)))
    print("  lines w(amplitude at kick 0.3; Re lambda):  " + "  ".join("%.3f(%.3f; %+.0e)" % (lam[i].imag, 0.6 * abs(st[i]), lam[i].real) for i in o))
    return lam, st
print("\nEXACT sticks w(amplitude):  " + "  ".join("%.3f(%.3f)" % (o_, a_) for a_, o_, _ in ex[:14]))
l2, s2_ = analyse(2, lambda g: flow(2, g), "RANK 2 (lambda_3 = 0)")
l3, s3_ = analyse(3, F.rate_herm, "RANK 3 (lambda_4 = 0)")
np.savez(S + "/rank3_poles.npz", l2=l2, s2=s2_, l3=l3, s3=s3_, ex_om=np.array([o_ for _, o_, _ in ex]), ex_amp=np.array([a_ for a_, _, _ in ex]))
# nearest-line table for the strongest exact sticks
print("\n  exact w (amp) | rank 2: nearest strong line, error | rank 3: nearest strong line, error    [strong = amplitude > 0.004]")
for a_, o_, _ in ex[:10]:
    row = "  %.3f (%.3f) |" % (o_, a_)
    for lam, st in ((l2, s2_), (l3, s3_)):
        m = (lam.imag > 1e-6) & (0.6 * np.abs(st) > 0.004); i = np.where(m)[0][np.argmin(np.abs(lam.imag[m] - o_))]
        row += "  %.3f (%.3f)  %+.3f |" % (lam[i].imag, 0.6 * abs(st[i]), lam[i].imag - o_)
    print(row)
