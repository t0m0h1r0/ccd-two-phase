from m3 import *
from scipy.linalg import qr,cho_factor,solve_triangular
WALL0=0
def sup(cf,mode):
    m=Mod(*cf)
    if min(t[2] for t in m.tri)<=0: return None
    h=m.h;N=m.N;nt=len(m.tri);nf=len(m.flen);m.solve(np.zeros((nt,2)),np.zeros(nf))
    M=np.zeros((m.nb,2*nt+nf))
    for t,(k,i,A,cc,v) in enumerate(m.tri): M[m.off[k]:m.off[k]+v.shape[1],2*t:2*t+2]=np.sqrt(A)*v.T
    M[:,2*nt:]=(m.B.T @ sp.diags(np.sqrt(m.flen/h))).toarray()
    n=2*nt+nf;D=np.eye(n);D[:2*nt,:2*nt]*=h*h
    if mode:
        A=np.array([t[2] for t in m.tri]);c=np.array([t[3] for t in m.tri]);Z=[]
        for a in range(3*N+1):
            for b in range(3*N+1):
                if a+b==0: continue
                ka,kb=np.pi*a,np.pi*b;nn=(1 if a else 2)*(1 if b else 2)/4  # ‖cos cos‖²
                g=np.stack([-ka*np.sin(ka*c[:,0])*np.cos(kb*c[:,1]),-kb*np.cos(ka*c[:,0])*np.sin(kb*c[:,1])],1)
                Z.append((np.sqrt(A)[:,None]*g).ravel()/((ka*ka+kb*kb)*np.sqrt(nn)))
        Z=np.array(Z);D[:2*nt,:2*nt]+=Z.T @ Z
    if WALL0:                                   # 外の壁の面の接線の荷重を外す
        for q,f in enumerate(m.ft):
            if f[0]=='e' and len(m.Es[f[1]])==1: M[:,2*nt+q]=0
    fr=np.setdiff1d(np.arange(len(m.X)),m.bd);G=(m.J.T @ M)[fr];G=G/np.linalg.norm(G,axis=1)[:,None]
    L=np.linalg.cholesky(D)                       # x = L^-T y, ‖y‖² = x'Dx
    Li=lambda B:solve_triangular(L,B.T,lower=True).T   # B L^-T
    G=Li(G);G=G/np.linalg.norm(G,axis=1)[:,None];Q,_=qr(G.T,mode='economic');MM=Li(M)
    C=m.C.toarray();I=MM-(MM @ Q) @ Q.T;Pm=-np.linalg.pinv(C,rcond=1e-10) @ I;cons=np.abs(C @ Pm+I).max()/np.abs(I).max()
    area=np.zeros(len(m.P))
    for (k,i,A,*_) in m.tri: area[k]+=A
    main={}
    for k,cl in enumerate(m.cell):
        if cl not in main or area[k]>area[main[cl]]: main[cl]=k
    est=[max((m.eid[frozenset((f[i],f[(i+1)%len(f)]))] for i in range(len(f))),key=lambda e:m.elen[e]) for f in m.P]
    idx=[est[main[cl]] for cl in main];Pm=Pm-Pm[idx].mean(0)
    return np.linalg.norm(h*Pm[idx],2)**2,np.linalg.norm(m.elen[:,None]*Pm,2)**2,cons
if __name__=='__main__':
    for N in (6,8,12,16):
        a=sup((N,.51,.487,.27),1);print('N',N,'S1* %.3f S2* %.3f 整合 %.0e'%a,end=' | ',flush=True)
        b=sup((N,.51,.487,.27),0);print('対照（⟨ρδa,∇ψ⟩ の項なし） S1 %.2f S2 %.2f'%b[:2],flush=True)
    for eps in (1e-1,1e-3,1e-5):
        r=[]
        for sg in (1,-1):
            for (cx,cy) in ((.5131,.4873),(.4711,.5307)):
                nd=np.array([round((cx+.19)*8)/8,round((cy+.19)*8)/8]);r.append(sup((8,cx,cy,np.hypot(nd[0]-cx,nd[1]-cy)+sg*eps/8),1))
        t=[sup((8,.5,.5,k/8+sg*eps/8),1) for k in (2,3) for sg in (1,-1)]
        for lab,q in (('節点',r),('先端',t)):
            g=[z for z in q if z];print(lab,'eps %g'%eps,len(g),'通り S1* %.3f S2* %.3f 整合 %.0e'%tuple(np.max(g,0)),flush=True)
