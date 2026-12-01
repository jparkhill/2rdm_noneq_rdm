"""Rung 1 of the maximum-entropy hierarchy, with and without the Hamiltonian in the relevant set.  H4, kT = 0.5.
Linear response at the FCI Gibbs state of  dK/dt = P(-i[H,K]),  P Kubo-Mori-orthogonal onto span(B):
  (a) B = one-body operators + H   (K = kappa_1 + beta' H: mean-field variables plus the energy)
  (b) B = rank-<=2 operators       (rung 2, for reference)
Sticks: frequency (strength); same conventions as tools/me_propagate.py section (1)."""
import sys; sys.argv = ["x"]
src = open("tools/me_propagate.py").read()
head, rest = src.split("for k in (2, 3, 4):"); body = rest.split("np.save(\"results/me_sticks_H4.npy\"")[0]
head = head.replace('bases = {2: onb(cone_ops["D"]), 3: onb(gram_sector(At)), 4: np.eye(n * n, dtype=complex)}', 'bases = {2: onb(cone_ops["D"])}').replace('bases[3].shape[1]', '0')
exec(head)
one = gram_sector([A[p] for p in range(M)]).reshape(-1, n * n); Hsec = np.asarray(Hs).real if np.asarray(Hs).shape == (n, n) else (Ue * es) @ Ue.conj().T
X = np.vstack([one, np.real(Hsec).reshape(1, -1)]).T; w, v = np.linalg.eigh(X.T @ X); keep = w > 1e-12 * w.max()
bases = {1: ((X @ v[:, keep]) / np.sqrt(w[keep])).astype(complex), 2: bases[2]}
print("dim span(one-body + H) = %d" % bases[1].shape[1])
exec("for k in (1, 2):" + body.replace('"ME k = %d" % k if k < 4 else "full space (check)"', '("one-body + H" if k == 1 else "rank <= 2")'))
