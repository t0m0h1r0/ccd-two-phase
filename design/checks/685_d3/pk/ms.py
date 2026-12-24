import sys; from t import *; import c as C, t, time, scipy.linalg as sl
from cb import Bext as B; t.B=B; C.t.B=B
def cells_rows(TC,x,y,i,k):
    a,da=B(x-i);b,db=B(y-k); n=len(x)
    u=(a[:,:,None]*db[:,None,:]).reshape(n,36)@TC; v=-(da[:,:,None]*b[:,None,:]).reshape(n,36)@TC; return u,v
def mono(x,y,c0): X,Y=x-c0[0],y-c0[1]; return np.stack([1+0*X,X,Y,X*X,X*Y,Y*Y],1)
g4,w4=np.polynomial.legendre.leggauss(4);g4=(g4+1)/2;w4=w4/2
g16,w16=np.polynomial.legendre.leggauss(16);g16=(g16+1)/2;w16=w16/2
def need(ph,ctr,W,dl):
    s=Sp(ph); D=max(dl); L=W+12
    rng=[(ctr[0]+a,ctr[1]+b) for a in range(-W,W+1) for b in range(-W,W+1)]
    idx={j:n for n,j in enumerate([j for j in rng if s.inner(j)])}; n=len(idx); T={}
    def TC(c):
        if c not in T:
            M=np.zeros((36,n)); bad=False
            for m,(a,b) in enumerate(itertools.product(range(6),range(6))):
                j=(c[0]+a-2,c[1]+b-2)
                if s.inner(j):
                    if j in idx: M[m,idx[j]]+=1
                else:
                    q=s.tie(j)
                    if q is None: bad=True; continue
                    for jj,e in q:
                        if jj in idx: M[m,idx[jj]]+=e
            T[c]=M
        return T[c]
    Gc={};Mc={};Hc={}; c0=ctr
    gx=np.repeat(g6,6);gy=np.tile(g6,6);gw=np.repeat(w6,6)*np.tile(w6,6)
    def cell(c):
        if c not in Gc:
            x,y=c[0]+gx,c[1]+gy; u,v=cells_rows(TC(c),x,y,*c); p=mono(x,y,c0); Gc[c]=(u.T*gw)@u+(v.T*gw)@v; Mc[c]=np.stack([(p.T*gw)@u,(p.T*gw)@v]); Hc[c]=(p.T*gw)@p
        return Gc[c],Mc[c],Hc[c]
    Den=np.zeros((n,n));Num=np.zeros((n,n)); LK=[]; cc=(ph.c[0]+dl[0],ph.c[1]+dl[1])
    def chord(fix,ax,lo,hi): # interval of the running coordinate inside moved phase, at fixed coordinate
        q=ph.r**2-(fix-cc[ax])**2; o=cc[1-ax]
        if ph.inn:
            if q<=0: return []
            return [(max(lo,o-q**.5),min(hi,o+q**.5))]
        if q<=0: return [(lo,hi)]
        return [(lo,min(hi,o-q**.5)),(max(lo,o+q**.5),hi)]
    for K in [(ctr[0]+a,ctr[1]+b) for a in range(-L,L+1) for b in range(-L,L+1)]:
        if not ph.meets(*K): continue
        i,k=K; rd=set()
        for a in range(6):
            for b in range(6):
                j=(i+a-2,k+b-2)
                if s.inner(j): rd.add(j)
                else: rd|={q for q,_ in s.tie(j)}
        P={(j[0]+a,j[1]+b) for j in rd for a in range(-3,3) for b in range(-3,3) if s.full(j[0]+a,j[1]+b)}
        if not any(abs(a-ctr[0])<=W+3 and abs(b-ctr[1])<=W+3 for a,b in P): continue
        G=np.zeros((n,n));M=np.zeros((2,6,n));H=np.zeros((6,6))
        for c in P: a,b,h=cell(c); G+=a;M+=b;H+=h
        Z=[np.linalg.solve(H,M[q]) for q in (0,1)]; GK=G-M[0].T@Z[0]-M[1].T@Z[1]; Den+=GK; N0=Num.copy()
        # strips
        reg=[]
        if dl[0]>0:
            for g,w in zip(g4,w4):
                x=i+1+dl[0]*g
                for lo,hi in chord(x,0,k+dl[1],k+1.):
                    if hi>lo: reg.append(((i+1,k),x+0*g16,lo+(hi-lo)*g16,dl[0]*w*(hi-lo)*w16))
        if dl[1]>0:
            for g,w in zip(g4,w4):
                y=k+1+dl[1]*g
                for lo,hi in chord(y,1,i+dl[0],i+1.):
                    if hi>lo: reg.append(((i,k+1),lo+(hi-lo)*g16,y+0*g16,dl[1]*w*(hi-lo)*w16))
        for nb,x,y,w in reg:
            p=mono(x,y,c0); a=cells_rows(TC(nb),x,y,*nb); b=cells_rows(TC(K),x,y,*K)
            for q in (0,1):
                r1=a[q]-p@Z[q]; r2=b[q]-p@Z[q]; d=r1-r2; sm=r1+r2; F=(d.T*w)@sm; Num+=(F+F.T)/2     # -ell = +int_strip(r r - r_K r_K)
        LK.append((K,Num-N0,(GK+GK.T)/2))
    lam=[]
    for K,NK,GK in LK:
        if not np.abs(NK).max()>0: lam.append((0.,K)); continue
        e_,q_=np.linalg.eigh(GK); kp=e_>e_[-1]*1e-12; X_=q_[:,kp]/np.sqrt(e_[kp]); leak=np.linalg.norm(NK@q_[:,~kp])/np.linalg.norm(NK) if (~kp).any() else 0.; lam.append((np.linalg.eigvalsh(X_.T@NK@X_)[-1]/D**3,K,leak))
    need.lam=lam; need.LK=LK
    Den=(Den+Den.T)/2; ev,Q=np.linalg.eigh(Den); keep=ev>ev[-1]*1e-12; X=Q[:,keep]/np.sqrt(ev[keep]); e,Y=np.linalg.eigh(X.T@Num@X); v=X@Y[:,-1]; 
    return e[-1]/D**3,(v@Den@v)/(v@v)/ev[-1],n,(~keep).sum()
if __name__=='__main__':
    t0=time.time(); D3=.002**3
    r=20.; top=20.; sg=lambda m:r-(r*r-m*m/4)**.5
    cases=[('generic45',Ph((.31,.17),r,True),(14,14)),
      ('apex m=6',Ph((0.,top+sg(6)+1e-3-r),r,True),(0,19)),
      ('apex 1 full',Ph((.5,top+sg(1)+1e-3-r),r,True),(0,19)),
      ('apex 1 full, wide',Ph((.5,top+sg(3)-1e-3-r),r,True),(0,19)),
      ('apex 0 full, e~sag',Ph((.5,top+sg(1)-1e-3-r),r,True),(0,19)),
      ('outer apex 1',Ph((.5,top+sg(3)-1e-3-r),r,False),(0,20))]
    def lm(A,G):
        e_,q_=np.linalg.eigh(G); kp=e_>e_[-1]*1e-12; X_=q_[:,kp]/np.sqrt(e_[kp]); return max(0.,np.linalg.eigvalsh(X_.T@A@X_)[-1])
    for nm,ph,ct in cases[:5]:
        dl=(.002,.002) if '45' in nm else (0,.002)
        z=need(ph,ct,4,dl); LK=need.LK; o=[]
        for R in (0,1,2,4,6):
            th={K:0. for K,_,_ in LK}
            for K,N_,_ in LK:
                if not np.abs(N_).max()>0: continue
                M=[(k2,g) for k2,_,g in LK if max(abs(k2[0]-K[0]),abs(k2[1]-K[1]))<=R]
                mu=lm(N_,sum(g for _,g in M))/D3
                for k2,_ in M: th[k2]+=mu
            v=np.array(list(th.values())); o.append('R%d max %.1e sum %.1e'%(R,v.max(),v.sum()))
        print(nm,'global %.1e |'%z[0],' | '.join(o),'%.0fs'%(time.time()-t0),flush=True)
