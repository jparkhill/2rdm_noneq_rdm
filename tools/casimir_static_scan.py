"""Static properties of the parameter-free second-order entropy closure (B2) versus interaction strength.
H(g) = h + g V on H4/STO-3G (M = 8, N = 4, 70 determinants), beta = 2.  For each g:
  exact canonical Gibbs state rho = exp(-beta H)/Z, and the model stationary state v_eq = argmax_v [S~(v) - beta E(v)] at fixed trace,
  S~ = S_1(gamma_1) - (1/2) sum |lambda'_2|^2 / w  (tools/casimir_closure_pt2.py).
Energy split (exact, linear in gamma_2): E = E_1 + E_mf + E_c,  E_1 = one-body, E_mf = two-body functional on the antisymmetrised
  product gamma_1 gamma_1, E_c = two-body functional on the cumulant lambda_2.   g = 0 isolates the grand-canonical/canonical error.
usage: tools/casimir_static_scan.py [g values ...]"""
import sys, numpy as np, scipy.linalg as sla
GS = [float(a) for a in sys.argv[1:]] or [0.0, 0.25, 0.5, 0.75, 1.0]
sys.path.insert(0, "."); sys.path.insert(0, "tools")
import torch, rank3_flow as r3
from molecular_2rdm import build_H_sector
_sys = r3.system
def _det(which):                                       # determinant basis: Ue = identity, so every map below is in the determinant basis
    S = _sys(which); S["Ue"] = np.eye(len(S["dets"])); S["es"] = np.real(np.diag(S["Hs"])).copy(); return S
r3.system = _det; _argv = sys.argv; sys.argv = ["x", "0", "exactG"]
exec(open("tools/casimir_closure.py").read().split("ad = lambda K, X")[0].split('"""', 2)[2])
src = open("tools/casimir_closure_pt2.py").read(); exec("ad = lambda K, X" + src.split("ad = lambda K, X")[2].split("# checks: determinant")[0])
h1, V2 = S["h"], S["V"]; H1 = build_H_sector(h1, 0 * V2, M, dets); HV = build_H_sector(0 * h1, V2, M, dets)
idv = coords(tn(np.eye(n))); proj = lambda x: x - idv * (idv @ x) / (idv @ idv); Pm = Ir - torch.outer(idv, idv) / (idv @ idv)
def hess(v): Hm = torch.stack([(kappa(v + 1e-4 * e) - kappa(v - 1e-4 * e)) / 2e-4 for e in Ir], 1); return 0.5 * (Hm + Hm.T)
L2m = L2f.reshape(M ** 4, r); c1 = coords(tn(H1)); cV = coords(tn(HV))
Wv = torch.linalg.lstsq(L2m.T.contiguous(), cV.to(Cx)[:, None]).solution[:, 0]          # two-body energy functional on gamma_2: E_2 = Re Wv . gamma_2
def parts(v, g_):
    g1 = torch.einsum("pqk,k->pq", L1, v.to(Cx)); g2 = (L2m @ v.to(Cx)); mf = (torch.einsum("pr,qs->pqrs", g1, g1) - torch.einsum("ps,qr->pqrs", g1, g1)).reshape(-1)
    return float(c1 @ v), g_ * float(torch.real(Wv @ mf)), g_ * float(torch.real(Wv @ (g2 - mf))), float(torch.linalg.norm(g2 - mf)) / 2, torch.linalg.eigvalsh(g1).cpu().numpy()[::2]
print("check: two-body functional reproduces <V> to %.1e" % float((torch.real(Wv @ (L2m @ coords(tn(np.eye(n) / n)).to(Cx))) - cV @ coords(tn(np.eye(n) / n))).abs()))
ve = None
for g_ in GS:
    Hs = H1 + g_ * HV; es_, U_ = np.linalg.eigh(Hs); p = np.exp(-beta * (es_ - es_[0])); p /= p.sum(); rho = (U_ * p) @ U_.T; vx = coords(tn(rho)); hvg = c1 + g_ * cV; kt = beta * hvg
    ve = vx.clone()
    for it in range(60):
        gr = proj(kappa(ve) - kt); Hm = hess(ve); step = -torch.linalg.lstsq(Pm @ Hm @ Pm - torch.outer(idv, idv), gr[:, None]).solution[:, 0]; ve = ve + proj(step)
        if float(step.norm()) < 1e-9: break
    evh = torch.linalg.eigvalsh(Pm @ Hm @ Pm); evh = evh[evh.abs() > 1e-7]; px, pm = parts(vx, g_), parts(ve, g_); Sx = float(-(p * np.log(p)).sum())
    print("g = %.2f  Newton %d (|grad| %.0e, Hessian max eig %.2e)" % (g_, it + 1, float(proj(kappa(ve) - kt).norm()), float(evh.max())))
    print("   exact: E %.5f = E1 %.5f + Emf %.5f + Ec %.5f ; |lambda_2| %.4f ; occ %s ; S %.4f ; S~(exact state) %.4f" % (sum(px[:3]), *px[:4], np.round(px[4], 4), Sx, Sm(vx)))
    print("   model: E %.5f = E1 %.5f + Emf %.5f + Ec %.5f ; |lambda_2| %.4f ; occ %s ; S~ %.4f" % (sum(pm[:3]), *pm[:4], np.round(pm[4], 4), Sm(ve)))
    print("   error: dE %.5f = dE1 %.5f + dEmf %.5f + dEc %.5f ; |v_eq - v_exact| %.4f ; dF = d(E - T S~ vs E - T S) %.5f ; min eig D/Q/G model %s exact %s" % (
        sum(pm[:3]) - sum(px[:3]), pm[0] - px[0], pm[1] - px[1], pm[2] - px[2], float((ve - vx).norm()), (sum(pm[:3]) - T * Sm(ve)) - (sum(px[:3]) - T * Sx),
        np.round([float(torch.linalg.eigvalsh(torch.einsum("ijab,ba->ij", cone_t[c], (Bt @ ve.to(Cx)).reshape(n, n))).min()) for c in "DQG"], 4),
        np.round([float(torch.linalg.eigvalsh(torch.einsum("ijab,ba->ij", cone_t[c], (Bt @ vx.to(Cx)).reshape(n, n))).min()) for c in "DQG"], 4)), flush=True)
