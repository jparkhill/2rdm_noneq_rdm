#!/usr/bin/env python3
"""Is the 3-RDM implied by the visible lift N-representable at t = 0?  D3 test (Mat_3(gamma_3) >= 0).
gamma_3^vis = sep_3(gamma_1, lambda_2) + B^+ B lambda_3   (the gamma_3 the Phi equation of tools/visible_flow.py runs on)
compared with the exact gamma_3 and with sep_3 alone (lambda_3 = 0), at the FCI Gibbs (kT = 0.5) and ground states,
unkicked and kicked (exp(-i 0.3 mu_x)).  Mat_3 is the full M^3 x M^3 matrix (antisymmetric copies only add zeros).
usage: tools/visible_lift_d3.py"""
src = open("tools/visible_flow.py").read()
exec(src)
def d3min(g3):
    A = g3.reshape(M ** 3, M ** 3); A = 0.5 * (A + A.conj().T)
    return float(torch.linalg.eigvalsh(A).min())
Uk = sla.expm(-1j * 0.3 * Mu)
for name in ("Gibbs", "ground"):
    rho0 = state_rho(name)
    for lab, rho in (("unkicked", rho0), ("kicked", Uk @ rho0 @ Uk.conj().T)):
        G = rdms(rho, (2, 3)); g1, tab = cum2(G[2]); s3 = F3._sum(F3.sep[3], tab); l3 = G[3] - s3
        lv = vis_project(l3)
        print("%-7s %-8s min eig Mat3: exact %+.2e | sep3 + vis(lambda3) %+.2e | sep3 only %+.2e | |vis l3|/|l3| %.3f"
              % (name, lab, d3min(G[3]), d3min(s3 + lv), d3min(s3), nrm(lv) / nrm(l3)), flush=True)
