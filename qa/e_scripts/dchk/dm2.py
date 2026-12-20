"""E: phase-wise definition of D's spaces (no Psi_k): V* = {v continuous, v|_alpha in S|_alpha}, Q* = {q: q|_alpha in (dS)|_alpha} (+ phase constants). h=1, mp 60."""
from dm import *
def region_basic(N,s1,s2):
    sp=Space(N,[],0); ints=intervals(N,[s1,s2])
    acc={reg:dict(pp=mp.zeros(N,N),dd=mp.zeros(N,N),d1=mp.zeros(N,1),len=mp.mpf(0)) for reg in ("L","H")}
    for a,b in ints:
        e=int(mp.floor(a)); mid=(a+b)/2; reg="H" if ((mid-s1)%N)<((s2-s1)%N) else "L"
        for x,w in zip(GX,GW):
            y=a+(b-a)*x; ww=w*(b-a); P,dP=sp.point(e,y-e)
            Pm=mp.matrix(P); dPm=mp.matrix(dP)
            acc[reg]['pp']+=ww*Pm*Pm.T; acc[reg]['dd']+=ww*dPm*dPm.T; acc[reg]['d1']+=ww*dPm; acc[reg]['len']+=ww
    # values at interfaces (phi_j is continuous)
    ph=[]
    for s in (s1,s2):
        s_=s%N; e=int(mp.floor(s_)); P,_=sp.point(e,s_-e); ph.append(mp.matrix(P).T)
    return acc,ph
def run_pw(N,theta,rs,kmodes,Nx=16,width=8):
    s1=mp.mpf(4)+mp.mpf(theta); s2=s1+(width if N==16 else width-1)
    acc,ph=region_basic(N,s1,s2)
    # V raw (2N): function-space plain Gram and constraint
    A=mp.zeros(2,2*N)
    for i in range(2):
        for j in range(N): A[i,j]=ph[i][0,j]; A[i,N+j]=-ph[i][0,j]
    ev,E=mp.eigsy(A.T*A); nullcols=[i for i in range(2*N) if ev[i]<mp.mpf(10)**-40]
    Z=mp.zeros(2*N,len(nullcols))
    for c,i in enumerate(nullcols):
        for r_ in range(2*N): Z[r_,c]=E[r_,i]
    def blk(L,H):  # block diagonal 2N x 2N
        M=mp.zeros(2*N,2*N)
        for i in range(N):
            for j in range(N): M[i,j]=L[i,j]; M[N+i,N+j]=H[i,j]
        return M
    PV=blk(acc['L']['pp'],acc['H']['pp']); gv=Z.T*PV*Z
    evv,Ev=mp.eigsy(gv); mxv=max(evv); keepv=[i for i in range(len(evv)) if evv[i]>mp.mpf(10)**-35*mxv]
    TV=mp.zeros(gv.rows,len(keepv))
    for c,i in enumerate(keepv):
        for r_ in range(gv.rows): TV[r_,c]=Ev[r_,i]/mp.sqrt(evv[i])
    ZV=Z*TV                                    # raw V coords -> orthonormal (plain L2) V basis   (2N x dimV)
    dimV=len(keepv)
    # Q raw: coords (dL(N), dH(N), aL, aH)
    nq_raw=2*N+2
    def qblk(reg_L,reg_H,wL,wH):
        M=mp.zeros(nq_raw,nq_raw)
        for (reg,w,off) in ((reg_L,wL,0),(reg_H,wH,N)):
            for i in range(N):
                for j in range(N): M[off+i,off+j]=w*reg['dd'][i,j]
                M[off+i,2*N+(0 if off==0 else 1)]=w*reg['d1'][i,0]; M[2*N+(0 if off==0 else 1),off+i]=w*reg['d1'][i,0]
            M[2*N+(0 if off==0 else 1),2*N+(0 if off==0 else 1)]=w*reg['len']
        return M
    out=dict(dimV=dimV)
    Gm0=qblk(acc['L'],acc['H'],1,1); T,nq,_=orth_basis(Gm0); out['dimQ']=nq
    # C raw (Q raw x V raw): int q v' ; v raw in coords (cL,cH)
    Craw=mp.zeros(nq_raw,2*N)
    for (reg,off) in ((acc['L'],0),(acc['H'],N)):
        for i in range(N):
            for j in range(N): Craw[off+i,off+j]=reg['dd'][i,j]
        Craw[2*N+(0 if off==0 else 1),off:off+N]=reg['d1'].T
    khs=kh2_table(Nx,kmodes)
    for r in rs:
        r=mp.mpf(r)
        Mv_raw=blk(acc['L']['pp'],r*acc['H']['pp']); Mv=ZV.T*Mv_raw*ZV
        Mu=T.T*qblk(acc['L'],acc['H'],1,r)*T; G=T.T*qblk(acc['L'],acc['H'],1,1/r)*T
        C=T.T*Craw*ZV; Sy=C*mp.inverse(Mv)*C.T; Sy=(Sy+Sy.T)/2
        clos=max(abs(x) for x in (G*Mu-mp.eye(nq))); Mui=mp.inverse(Mu)
        rec=dict(closure=clos)
        sv=mp.svd_r(C,compute_uv=False); mx=max(sv); rec['kernel_k0']=nq-sum(1 for x in sv if x>=mp.mpf(10)**-30*mx)
        for mm,(kh,k2) in khs.items():
            lam=geneig_min(kh*Mui+Sy,G); rec[mm]=dict(lam_min=lam[0],ratio=lam[0]/kh)
        mu=geneig_min(Sy,G); rec['mu']=[x for x in mu if x>mp.mpf(10)**-30][:3]
        out[str(r)]=rec
    return out
