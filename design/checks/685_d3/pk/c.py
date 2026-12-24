from t import *
import t, time
def B(tt):
    f=lambda x,p:sum((-1)**k*comb(6,k)*np.maximum(x+3-k,0)**p for k in range(7))
    X=[tt-(a-2) for a in range(6)]
    return np.array([f(x,5)/120+f(x,3)/360 for x in X]).T, np.array([f(x,4)/24+f(x,2)/120 for x in X]).T
t.B=B; U,V=rows(tx,ty); RF=np.linalg.qr(np.vstack([U*ww[:,None],V*ww[:,None]]))[1]
J6=np.array([(-1)**k*comb(6,k) for k in range(7)])/60  # jump of phi''' at x=-3+k
def an(ph,K):
    s=Sp(ph); i,k=K; idx={}; col=lambda j: idx.setdefault(j,len(idx))
    def expand(j):
        if s.inner(j): return [(j,1.)]
        return s.tie(j)
    ns=[(i+a,k+b) for a in range(-3,5) for b in range(-3,5)]   # K's nodes + those of the 4 edge jumps
    rd=set(); ex={}
    for j in ns:
        if -2<=j[0]-i<=3 and -2<=j[1]-k<=3 or s.inner(j) or s.tie(j) is not None: ex[j]=expand(j)
    for j in [(i+a-2,k+b-2) for a in range(6) for b in range(6)]: rd|={q for q,_ in ex[j]}
    P={(j[0]+a,j[1]+b) for j in rd for a in range(-3,3) for b in range(-3,3) if s.full(j[0]+a,j[1]+b)}
    for c in P:
        for a in range(6):
            for b in range(6): col((c[0]+a-2,c[1]+b-2))
    n=len(idx); P=sorted(P); AP=np.zeros((36*len(P),n))
    for z,c in enumerate(P):
        A=RF if ph.full(*c,off=-D) else np.linalg.qr(cellrows(ph.pts(*c,-D),*c))[1]
        AP[36*z:36*z+36,[col((c[0]+a-2,c[1]+b-2)) for a in range(6) for b in range(6)]]=A
    T=np.zeros((36,n))
    for m,j in enumerate([(i+a-2,k+b-2) for a in range(6) for b in range(6)]):
        for q,e in ex[j]: T[m,idx[q]]+=e
    AK=cellrows(ph.pts(i,k,D),i,k)@T
    G=AP.T@AP; Ur,S,Vt=np.linalg.svd(AP,full_matrices=False); r=(S>S[0]*1e-12).sum(); W=Vt[:r].T/S[:r]
    nul=np.linalg.norm(AK@Vt[r:].T)/np.linalg.norm(AK)
    C2=np.linalg.norm(AK@W,2)**2; ck=0
    # edges: v_t and jump on the part of the edge inside the phase
    for ax in (0,1):
        for side in (0,1):
            line=(i if ax==0 else k)+side; base=(k if ax==0 else i); g=np.linspace(0,1,41)[:-1]+1/80
            xs=(np.full(40,float(line)),base+g) if ax==0 else (base+g,np.full(40,float(line)))
            rr=np.hypot(xs[0]-ph.c[0],xs[1]-ph.c[1]); m=rr<ph.r+D if ph.inn else rr>ph.r-D
            if not m.any(): continue
            b0,_=B(g[m]); _,d1=B(np.array([float(side)]) )   # d/dn of phi at the edge, nodes of K
            Vt_=np.zeros((m.sum(),n)); Jt=np.zeros((m.sum(),n)); ok=True
            for a in range(6):
                for b in range(6):
                    j=(i+a-2,k+b-2); co=d1[0,a]*b0[:,b] if ax==0 else d1[0,b]*b0[:,a]
                    for q,e in ex[j]: Vt_[:,idx[q]]+=e*co
            for p in range(7):
                for b in range(6):
                    j=(line-3+p,k+b-2) if ax==0 else (i+b-2,line-3+p)
                    if j not in ex:
                        if (0<=line-3+p-((i if ax==0 else k)-2)<=5): ok=False
                        continue
                    for q,e in ex[j]:
                        if q in idx: Jt[:,idx[q]]+=J6[6-p]*b0[:,b]*e
            F=(Vt_@W).T@(Jt@W)/40/3; ck+=np.abs(np.linalg.eigvalsh((F+F.T)/2)).max()
    return C2,ck,len(P),nul
if __name__=='__main__':
    print('tool: phi at int',B(np.array([0.]))[0], 'sum',B(np.array([.37]))[0].sum())
    t0=time.time(); rng=np.random.default_rng(7)
    for inn in (True,False):
        for r in (2.84,4.,8.,20.,50.,200.):
            sag=r-(r*r-.25)**.5; top=np.ceil(r); cs=[tuple(rng.random(2)) for _ in range(4)]+[(cx,top+e-r) for e in (.01,.3,.9) for cx in (.5,0.)]
            for m in (1,2,3): # exactly m full cells in the top row
                s_=r-(r*r-m*m/4)**.5; cs+= [((m%2)/2,top+s_+1e-3-r),((m%2)/2,top+s_-1e-3-r)]
            R=[]
            for c in cs:
                ph=Ph(c,r,inn); cand=[]
                for (ax,ay) in ((0,1),(.7071,.7071),(.97,.24)):
                    px,py=int(np.floor(c[0]+r*ax)),int(np.floor(c[1]+r*ay)); w=3 if ax==0 else 1
                    cand+=[(px+a,py+b) for a in range(-w,w+1) for b in range(-2,3)]
                for K in set(cand):
                    if ph.meets(*K) and not ph.full(*K) and ph.pts(*K,D): R.append((*an(ph,K),c,K))
            a=np.array([x[:4] for x in R]); j=a[:,0].argmax(); jj=a[:,1].argmax()
            print(inn,r,'n',len(a),'C2 med %.1e max %.1e | ck med %.1e max %.1e | cells max %d | null %.0e'%(np.median(a[:,0]),a[j,0],np.median(a[:,1]),a[jj,1],a[:,2].max(),a[:,3].max()),R[j][4],R[j][5],'%.0fs'%(time.time()-t0),flush=True)
