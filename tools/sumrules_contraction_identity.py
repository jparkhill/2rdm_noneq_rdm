import sys; sys.argv=["x"]
src=open("tools/sumrules.py").read().split("w = np.exp(-(es - es[0])")[0]
exec(src)
for lab,rho in (("ground",np.outer(Ue[:,0],Ue[:,0].conj())),("Gibbs",(lambda w:(Ue*w)@Ue.conj().T)(np.exp(-(es-es[0])/0.5)/np.exp(-(es-es[0])/0.5).sum()))):
    Uk=sla.expm(-1j*0.3*Mu); rk=Uk@rho@Uk.conj().T; Gk=rdms(rk); Gd=rdms(-1j*(Hs@rk-rk@Hs))
    # rank 2: error of contracted F0 vs exact g1dot, against EOM_1 linear response to Delta = Tr_3 g3rec/(N-2) - g2
    E2=th.g1_of(r2_F0((Gk[2],))[0])-Gd[1]; D=torch.einsum("pvsqws->pvqw",rec3_of(Gk[2]))/(N-2)-Gk[2]
    L=th.exact_g1dot(th.g1_of(Gk[2]),Gk[2]+D)-th.exact_g1dot(th.g1_of(Gk[2]),Gk[2])
    s=float((torch.vdot(L.flatten(),E2.flatten())/torch.vdot(L.flatten(),L.flatten())).real)
    print(lab,"rank2: best scale s=%.6f, residual %.2e of %.2e"%(s,nrm(E2-s*L),nrm(E2)))
    g1k,g2k,tabk=F3.lower(Gk[3]); E3=c3(F3.rate_herm(Gk[3]))-Gd[2]
    D3=torch.einsum("pvxsqwys->pvxqwy",F3.sep4(tabk))/(N-3)-Gk[3]
    L3=F3.rate2(g2k,Gk[3]+D3)-F3.rate2(g2k,Gk[3])
    s=float((torch.vdot(L3.flatten(),E3.flatten())/torch.vdot(L3.flatten(),L3.flatten())).real)
    print(lab,"rank3: best scale s=%.6f, residual %.2e of %.2e"%(s,nrm(E3-s*L3),nrm(E3)))
    # does the gamma_1 rate error of unprojected rank 3 follow from Tr_3 Tr_4 gamma_4^rec?
    E1=torch.einsum("psqs->pq",c3(F3.rate_herm(Gk[3])))/(N-1)-Gd[1]
    g2eff=torch.einsum("pvstqwst->pvqw",F3.sep4(tabk))/((N-3)*(N-2))
    L1=th.exact_g1dot(g1k,g2eff)-th.exact_g1dot(g1k,g2k)
    s=float((torch.vdot(L1.flatten(),E1.flatten())/torch.vdot(L1.flatten(),L1.flatten())).real)
    print(lab,"rank3 gamma_1: best scale s=%.6f, residual %.2e of %.2e"%(s,nrm(E1-s*L1),nrm(E1)))
