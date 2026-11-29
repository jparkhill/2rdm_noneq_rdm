#!/usr/bin/env python3
"""Which constraint fails first along the (X, Phi)+T run from the kicked FCI Gibbs state (kT = 0.5)?
Every 0.5 a.u.: min eig of the pair cones D/Q/G of X (the only ones the tangent term T acts on), and min eig of
Mat_3 on sorted triples (D3) for the 3-RDM the Phi equation actually runs on,
gamma_3^vis = sep_3(gamma_1, lambda_2) + B^+ (delta_H + Phi_perp)   (never constrained), plus |Phi_perp|.
Exact clearances printed first.  RK4 dt = 0.01, to 20 a.u. or divergence.
usage: tools/visible_constraint_timeline.py"""
import itertools
exec(open("tools/visible_flow.py").read())
tri = torch.as_tensor(np.array([a * M * M + b * M + c for a, b, c in itertools.combinations(range(M), 3)]), device=dev)
def d3min(g3):
    A = g3.reshape(M ** 3, M ** 3)[tri][:, tri]; A = 0.5 * (A + A.conj().T); return float(torch.linalg.eigvalsh(A).min())
def g3vis(y):
    g2, phi = y; g1, tab = cum2(g2); dH = delta_H(g1, g2, th.F0(g1, g2))
    v = phi.clone(); v[:n2v] = vec2(dH + mat2(phi[:n2v])); return F3._sum(F3.sep[3], tab) + ten3(LIFT @ v)
Uk = sla.expm(-1j * 0.3 * Mu); rho = Uk @ state_rho("Gibbs") @ Uk.conj().T
G = rdms(rho, (2, 3)); phi = exact_phi(G)[0]
print("exact kicked Gibbs: D/Q/G %+.2e %+.2e %+.2e  D3 %+.2e" % (*cone_mins(G[2]), d3min(G[3])), flush=True)
y = (G[2], phi); dt = 0.01
print("   t    X: D        Q        G      | gamma3^vis D3 | |Phi_perp|")
for k in range(2001):
    if k % 50 == 0:
        print("%5.1f  %+.2e %+.2e %+.2e | %+.2e | %.4f" % (k * dt, *cone_mins(y[0]), d3min(g3vis(y)), nrm(y[1])), flush=True)
        if not nrm(y[1]) < 20: break
    y = rk4(vis_rate, y, dt); y = (0.5 * (y[0] + y[0].permute(2, 3, 0, 1).conj()), y[1])
