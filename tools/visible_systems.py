#!/usr/bin/env python3
r"""Test systems for the extensivity screen of tools/visible_flow.py.
  "H3"   : bent H3, STO-3G, M = 6, N = 3 (tools/rank3_flow.system).
  "H3+H" : DIRECT SUM of that H3 (orbitals 0..5, 3 electrons) with a non-interacting two-spin-orbital fragment B
           (orbitals 6, 7, 1 electron): h = h_A (+) h_B, V = V_A (+) V_B, no cross elements at all (the exact
           infinite-separation limit).  h_B = [[-0.5, 0.1], [0.1, -0.3]], V_B[6,7,6,7] = 0.7746 (antisymmetrised).
           M = 8, N = 4.  The spectator is deliberately generic (a test of the algebra, not of chemistry).
Product states are built at the wavefunction / density-operator level and RDMs taken afterwards."""
import numpy as np, scipy.linalg as sla
HB = np.array([[-0.5, 0.1], [0.1, -0.3]]); JB = 0.7746
MUB = np.array([[2.0, 0.3], [0.3, 2.0]])

def get(name):
    import rank3_flow as r3, commutator_structure as cs
    from molecular_2rdm import build_H_sector, sector
    SA = r3.system("H3")
    if name == "H3": return SA
    assert name == "H3+H"
    MA, M, N = SA["M"], SA["M"] + 2, SA["N"] + 1
    h = np.zeros((M, M)); h[:MA, :MA] = np.real(SA["h"]); h[MA:, MA:] = HB
    V = np.zeros((M,) * 4); V[:MA, :MA, :MA, :MA] = np.real(SA["V"])
    a, b = MA, MA + 1; V[a, b, a, b] = V[b, a, b, a] = JB; V[a, b, b, a] = V[b, a, a, b] = -JB
    mu1 = np.zeros((M, M)); mu1[:MA, :MA] = np.real(SA["mu1"]); mu1[MA:, MA:] = MUB
    dets = sector(M, N); Hs = build_H_sector(h, V, M, dets); es, Ue = np.linalg.eigh(Hs)
    return dict(M=M, N=N, h=h, V=V, dets=dets, Hs=Hs, es=es, Ue=Ue, Mu=cs.sector_operator(mu1, M, dets), mu1=mu1, SA=SA)

def fragment_states(SA, kick=0.3, kT=0.5):
    """rho_A (sector matrix of H3) for 'pure' = kicked ground state and 'mixed' = kicked Gibbs state; rho_B (2 x 2)."""
    es, Ue = SA["es"], SA["Ue"]; Uk = sla.expm(-1j * kick * SA["Mu"])
    # the H3 ground state is a degenerate doublet: fix the vector deterministically (projection of a fixed vector)
    k = es - es[0] < 1e-8; ref = np.cos(1.0 + np.arange(len(es))); v0 = Ue[:, k] @ (Ue[:, k].conj().T @ ref); v0 /= np.linalg.norm(v0)
    gs = np.outer(v0, v0.conj()); w = np.exp(-(es - es[0]) / kT); w /= w.sum(); gib = (Ue * w) @ Ue.conj().T
    cB = np.array([np.cos(0.7), np.sin(0.7) * np.exp(0.4j)])
    return {"pure": (Uk @ gs @ Uk.conj().T, np.outer(cB, cB.conj())),
            "mixed": (Uk @ gib @ Uk.conj().T, np.array([[0.7, 0.2 + 0.1j], [0.2 - 0.1j, 0.3]]))}

def product_rho(S, rhoA, rhoB):
    """rho_A (x) rho_B in the N-electron sector basis of the direct-sum system.  With the convention
    |s> = a+_{p1} a+_{p2} ..|0>, p1 < p2 < .., and all B orbitals above all A orbitals, the product amplitude carries
    no sign."""
    SA = S["SA"]; MA = SA["M"]; idx = {d: i for i, d in enumerate(S["dets"])}
    pos = np.array([[idx[dA | (1 << (MA + b))] for b in range(2)] for dA in SA["dets"]])        # (nA, 2)
    rho = np.zeros((len(S["dets"]),) * 2, dtype=complex)
    rho[pos.reshape(-1)[:, None], pos.reshape(-1)[None, :]] = np.kron(rhoA, rhoB)
    return rho
