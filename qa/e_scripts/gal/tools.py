from gal import *
ok=True
def row(n,c,d):
    global ok; ok&=bool(c); print(("PASS " if c else "FAIL ")+n+" : "+d,flush=True)
N=32; al=0.25; h=1/N; ints=(al*h,al*h+0.5); V=VG(N,3,ints)
rng=np.random.default_rng(3)
xt=np.sort(rng.uniform(0,1,60)); 
# avoid points within 1e-4 h of breakpoints
br=V.breaks(); xt=np.array([x for x in xt if np.abs(((x-br)+h/2)%h-h/2)[...].min()>1e-3*h and np.abs(x-np.array(ints)).min()>1e-3*h])
ep=1e-6*h
P1,_=V.eval(xt+ep); P0,_=V.eval(xt-ep); _,dP=V.eval(xt)
fd=(P1-P0)/(2*ep); rel=np.abs(fd-dP).max()/np.abs(dP).max()
row("T1 dPhi vs central difference (interior points)",rel<=1e-6,"rel=%.2e"%rel)
# T2 continuity and k-th derivative jump of chi_k at s
s=ints[0]; e1=1e-7*h
Pm,dPm=V.eval(np.array([s-e1])); Pp,dPp=V.eval(np.array([s+e1]))
okc=True; det=[]
for k in (1,2,3):
    j=N+(k-1)
    jump0=abs(Pp[0,j]-Pm[0,j]); 
    # k-th derivative jump = 1 : check k=1 via dPhi; k>=2 via 2nd FD of dPhi
    if k==1: jk=dPp[0,j]-dPm[0,j]
    else:
        ee=1e-5*h
        _,dA=V.eval(np.array([s+e1+ee,s+e1])); _,dB=V.eval(np.array([s-e1,s-e1-ee]))
        d2p=(dA[0,j]-dA[1,j])/ee; d2m=(dB[0,j]-dB[1,j])/ee
        jk=d2p-d2m if k==2 else None
    det.append((k,jump0,jk))
row("T2 chi_k continuous at s; chi_1' jump=1; chi_2'' jump=1",all(d[1]<=1e-6 for d in det) and abs(det[0][2]-1)<=1e-5 and abs(det[1][2]-1)<=1e-3,str(["k=%d val-jump=%.1e kth-jump=%s"%(d[0],d[1],d[2]) for d in det]))
# T3 stiffness for mu=1 : symmetric, PSD, constants null; smooth sin order
def stiff(V,mufun,xlo=None):
    xq,wq=quad(V.breaks()); P,dP=V.eval(xq); mu=mufun(xq)
    return (dP*(mu*wq)[:,None]).T @ dP, xq,wq,P,dP
K,xq,wq,P,dP=stiff(V,lambda x:np.ones_like(x))
one=np.zeros(V.nd); one[:N]=1
row("T3 K sym, PSD, K*1=0 (mu=1)",np.abs(K-K.T).max()<=1e-12*np.abs(K).max() and np.abs(K @ one).max()<=1e-10*np.abs(K).max() and np.linalg.eigvalsh((K+K.T)/2).min()>=-1e-9*np.abs(K).max(),
    "asym=%.1e K1=%.1e eigmin=%.1e"%(np.abs(K-K.T).max()/np.abs(K).max(),np.abs(K @ one).max()/np.abs(K).max(),np.linalg.eigvalsh((K+K.T)/2).min()/np.abs(K).max()))
# T4 mu=1 smooth manufactured sin(4 pi x)/(4 pi): Galerkin error order
errs=[]
for Nn in (16,32,64):
    Vn=VG(Nn,3,(0.25/Nn,0.25/Nn+0.5)); Kn,xq,wq,Pn,dPn=stiff(Vn,lambda x:np.ones_like(x))
    f=4*np.pi*np.sin(4*np.pi*xq); rhs=(Pn*(f*wq)[:,None]).T @ np.ones(len(xq)) if False else (Pn*(wq*f)[:,None]).sum(0)
    xn=np.arange(Nn)/Nn; Pnn,_=Vn.eval(xn+1e-9) if False else Vn.eval((xn+0.5/Nn)); 
    # nodal values via eval at nodes: use points just right of node (nodes are breaks) ; use tiny offset
    Pnd,_=Vn.eval(xn+1e-12)
    rowc=Pnd.mean(0); A=np.zeros((Vn.nd+1,Vn.nd+1)); A[:Vn.nd,:Vn.nd]=Kn; A[:Vn.nd,Vn.nd]=rowc; A[Vn.nd,:Vn.nd]=rowc
    sol=np.linalg.solve(A,np.concatenate([rhs,[0.0]])); uh=Pnd @ sol[:Vn.nd]; ue=np.sin(4*np.pi*xn)/(4*np.pi)
    errs.append(np.abs((uh-uh.mean())-(ue-ue.mean())).max())
sl=[np.log2(errs[i]/errs[i+1]) for i in range(2)]
row("T4 mu=1 smooth: Galerkin error order >= 4",all(s>=4 for s in sl),"errs=%s slopes=%s"%(["%.2e"%e for e in errs],["%.2f"%s for s in sl]))
print("ALL PASS" if ok else "SOME FAIL")
