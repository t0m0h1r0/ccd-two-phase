import sys; sys.path[:0]=['../xt','../pk']
import x4; from x4 import *; import x2
def bfun(D,d0,c):   # C1, second derivative +-c, kinks at x = int - D d0/2
    def b(x):
        t=(np.asarray(x,float)+D*d0/2)%2.; u=t%1.; return D*c/2*(u*u-u)*np.where(t<1,1.,-1.)
    return b
def rule(ph,K,cx_,cy_,off,n):
    """iterated Gauss, outer x: cell K cut by phase, by x in cx_, by y = c + off(x) for c in cy_."""
    i,k=K; X0,Y0=ph.c; R=ph.r; br=[float(i),i+1.]+[x for x in cx_]+[X0-R,X0+R]
    for c,o in [(k,None),(k+1,None)]+[(c,off) for c in cy_]:
        for sg in (-1,1):
            q=R*R-(c-Y0)**2
            if q<=0: 
                if q<-.2: continue
                q=0.
            x=X0+sg*q**.5
            if o is not None:
                ok=True
                for _ in range(60):
                    q=R*R-(c+float(o(x))-Y0)**2
                    if q<0: ok=False; break
                    x=X0+sg*q**.5
                if not ok: continue
            br.append(x)
    br=sorted(b for b in set(br) if i<=b<=i+1); g,w=gl(n); g=(g+1)/2; w=w/2; X=[];Y=[];W=[]
    for a,b in zip(br[:-1],br[1:]):
        if b-a<1e-15: continue
        x=a+(b-a)*g; q=np.maximum(R*R-(x-X0)**2,0.); s_=np.sqrt(q); ins=(x>X0-R)&(x<X0+R)
        cv=[np.full(n,float(k))]+[c+off(x) for c in sorted(cy_)]+[np.full(n,k+1.)]
        cv=[np.clip(v,k,k+1) for v in cv]; bands=[(Y0-s_,Y0+s_)] if ph.inn else [(np.full(n,-1e9),np.where(ins,Y0-s_,Y0)),(np.where(ins,Y0+s_,Y0),np.full(n,1e9))]
        if ph.inn: bands=[(np.where(ins,bands[0][0],0),np.where(ins,bands[0][1],-1))]
        for lo,hi in bands:
            for u,v in zip(cv[:-1],cv[1:]):
                p=np.maximum(u,lo); q=np.minimum(v,hi); l=np.maximum(q-p,0.)
                if l.max()<=0: continue
                X.append(np.repeat(x,n)); Y.append((p[:,None]+l[:,None]*g).ravel()); W.append(((b-a)*w[:,None]*l[:,None]*w).ravel())
    if not X: return None
    X,Y,W=map(np.concatenate,(X,Y,W)); m=W>0; return X[m],Y[m],W[m]
def swap(ph): return Ph((ph.c[1],ph.c[0]),ph.r,ph.inn)
def rules(ph,K,D,d,c,nn=None):
    """old rule (previous overlap points), overlap rule, map; orientation by the normal."""
    xm,ym=K[0]+.5-ph.c[0],K[1]+.5-ph.c[1]; sw=abs(xm)>abs(ym); p=swap(ph) if sw else ph; k=(K[1],K[0]) if sw else K; e=(d[1],d[0]) if sw else d
    b=bfun(D,e[0],c); n=12 if ph.full(*K) else 24
    o1=lambda x: D*e[1]+b(np.asarray(x)-D*e[0]); o2=lambda x:-D*e[1]-b(x)
    cx=lambda s:[v for v in (k[0]+s*D*e[0],k[0]+1+s*D*e[0]) if k[0]<v<k[0]+1]
    ra=rule(p,k,cx(1),[k[1],k[1]+1],o1,n); rb=rule(p,k,cx(-1),[k[1],k[1]+1],o2,nn or n)
    def Phi(x,y):
        if sw: x,y=y,x
        X,Y=x+D*e[0],y+D*e[1]+b(x); return (Y,X) if sw else (X,Y)
    f=lambda r:(r[1],r[0],r[2]) if sw else r
    return (f(ra),f(rb),Phi) if ra is not None and rb is not None else None
def run_old(ph,ctr,W,d,D,c,sel=None,t5=False,t6=False):
    s=Sp(ph); xt=XT(s,0); LL=W+12; c0=ctr
    nodes=[j for j in ((ctr[0]+a,ctr[1]+b) for a in range(-W,W+1) for b in range(-W,W+1)) if s.inner(j)]; ni={j:n for n,j in enumerate(nodes)}
    ed=sorted({e for (a,b) in nodes for e in ((0,a,b),(0,a,b-1),(1,a,b),(1,a-1,b)) if xt.free(e)}); ei={e:n for n,e in enumerate(ed)}; n=len(ed)
    dm=np.zeros((n,len(nodes)))
    for e,m in ei.items():
        for p,sg in zip(ends(e),(-1.,1.)):
            if p in ni: dm[m,ni[p]]+=sg
    T={}; t2=[0.]
    loc=lambda q:[(0,q[0]+a-2,q[1]+b-2) for a in range(6) for b in range(5)]+[(1,q[0]+a-2,q[1]+b-2) for a in range(5) for b in range(6)]
    def TC(q0):
        if q0 not in T:
            M=np.zeros((60,n)); M0=np.zeros((36,len(nodes))); L=loc(q0)
            for m,e in enumerate(L):
                for q,w in ([(e,1.)] if xt.free(e) else xt.tie(e)):
                    if q in ei: M[m,ei[q]]+=w
            for m,(a,b) in enumerate(itertools.product(range(6),range(6))):
                j=(q0[0]+a-2,q0[1]+b-2)
                for q,w in ([(j,1.)] if s.inner(j) else s.tie(j)):
                    if q in ni: M0[m,ni[q]]+=w
            dl_=np.zeros((60,36))
            for m,e in enumerate(L):
                for p,sg in zip(ends(e),(-1.,1.)): dl_[m,(p[0]-q0[0]+2)*6+p[1]-q0[1]+2]=sg
            t2[0]=max(t2[0],np.abs(M@dm-dl_@M0).max()/max(1.,np.abs(M).max())); T[q0]=M
        return T[q0]
    def basis(q0,x,y):
        a,da=B(x-q0[0]);b,db=B(y-q0[1]);fa,fb=flat(da),flat(db); m=len(x)
        return (a[:,:,None]*fb[:,None,:]).reshape(m,30), -(fa[:,:,None]*b[:,None,:]).reshape(m,30)
    def wt(q0):
        nx,ny=max(q0[0]-ph.c[0],ph.c[0]-q0[0]-1,0),max(q0[1]-ph.c[1],ph.c[1]-q0[1]-1,0); fx,fy=max(abs(q0[0]-ph.c[0]),abs(q0[0]+1-ph.c[0])),max(abs(q0[1]-ph.c[1]),abs(q0[1]+1-ph.c[1]))
        return min(1.,max(0.,2*((ph.r-np.hypot(fx,fy)) if ph.inn else (np.hypot(nx,ny)-ph.r))))
    g1,w1=gl(12); g1=(g1+1)/2; w1=w1/2; hx=np.repeat(g1,12);hy=np.tile(g1,12);hw=np.repeat(w1,12)*np.tile(w1,12); sq=np.sqrt(hw)[:,None]; Cc={}
    def full(q0):
        if q0 not in Cc: x,y=q0[0]+hx,q0[1]+hy; u,v=basis(q0,x,y); M=TC(q0); Cc[q0]=(x,y,u@M[:30]*sq,v@M[30:]*sq)
        return Cc[q0]
    Gl=[(lambda u:(u.T*hw)@u)(u) for u in basis((0,0),hx,hy)]; Li=[np.linalg.inv(np.linalg.cholesky(g)).T for g in Gl]
    pw={};p0={};out=[];t1=t4=t5v=0.
    for K in [(ctr[0]+a,ctr[1]+b) for a in range(-LL,LL+1) for b in range(-LL,LL+1)]:
        if not ph.meets(*K): continue
        if sel and K not in sel: continue
        rd=set()
        for e in loc(K):
            for q,_ in ([(e,1.)] if xt.free(e) else xt.tie(e)): rd|=set(ends(q))
        P=sorted({(j[0]+a,j[1]+b) for j in rd for a in range(-3,3) for b in range(-3,3) if s.full(j[0]+a,j[1]+b)})
        if not any(abs(a-ctr[0])<=W+3 and abs(b-ctr[1])<=W+3 for a,b in P): continue
        R_=rules(ph,K,D,d,c,3 if (t6 and ph.full(*K)) else None)
        if R_ is None: continue
        ra,rb,Phi=R_
        if t5: rb=ra
        ref=ph.pts(*K,0.) if not ph.full(*K) else None; area=ref[2].sum() if ref is not None else 1.
        t1=max(t1,abs(ra[2].sum()-area),abs(rb[2].sum()-area)); wa,wb=ra[2],rb[2]*(ra[2].sum()/rb[2].sum())
        F=[full(q) for q in P]; mp=[mono(*Phi(f[0],f[1]),c0)*sq for f in F]
        Q,Rq=np.linalg.qr(np.vstack(mp)); A=[np.vstack([f[2+q] for f in F]) for q in (0,1)]; A=np.vstack([a-Q@(Q.T@a) for a in A])
        ws=[wt(q) for q in P]; Hw=sum(w*(m.T@m) for w,m in zip(ws,mp)); Lw=np.linalg.inv(np.linalg.cholesky(Hw))   # q_a = Lw mono, q_0 const
        Zw=[Lw@sum(w*(m.T@f[2+q]) for w,m,f in zip(ws,mp,F)) for q in (0,1)]   # coefficients of Pi^w v
        _,S,V=np.linalg.svd(np.linalg.qr(A)[1]); kp=S>S[0]*1e-10; Xk=V[kp].T/S[kp]; nl=V[~kp].T
        def vals(r,X_):
            u,v=basis(K,r[0],r[1]); M=TC(K); q=mono(*Phi(r[0],r[1]),c0)@Lw.T; return u,v,q,[u@(M[:30]@X_)-q@(Zw[0]@X_),v@(M[30:]@X_)-q@(Zw[1]@X_)]
        ua,va,qa,Ra=vals(ra,Xk); ub,vb,qb,Rb=vals(rb,Xk)
        N=sum((r.T*wa)@r for r in Ra)-sum((r.T*wb)@r for r in Rb); m1=max(0.,-np.linalg.eigvalsh((N+N.T)/2)[0])
        LQ=np.vstack([(qa.T*wa)@r for r in Ra])-np.vstack([(qb.T*wb)@r for r in Rb]); m2=np.linalg.norm(LQ,2)
        E=(qa.T*wa)@qa-(qb.T*wb)@qb; sK=np.linalg.norm(E[:,1:])
        C2=np.linalg.eigvalsh(sum((r.T*wa)@r for r in Ra))[-1]
        ep=max(np.abs(np.linalg.eigvalsh(L.T@((u.T*wa)@u-(z.T*wb)@z)@L)).max() for u,z,L in ((ua,ub,Li[0]),(va,vb,Li[1])))
        if nl.shape[1]:
            Rn=vals(ra,nl)[3]; Mn=TC(K); den=np.sqrt(((ua@(Mn[:30]@nl))**2).sum()+((va@(Mn[30:]@nl))**2).sum())
            nr_=np.sqrt(sum((r**2).sum() for r in Rn)); t4=max(t4,nr_/max(den,np.sqrt(len(wa))*np.abs(Mn).max()*1e-3))
        t5v=max(t5v,m1,m2,sK)
        for q,w in zip(P,ws):
            pw[q]=pw.get(q,0.)+2*max(m1,m2)
            if w>0: p0[q]=p0.get(q,0.)+2*sK
        out.append((K,bool(ph.full(*K)),m1,m2,sK,C2,ep,area))
    tool=dict(n=n,K=len(out),T1=t1,T2=t2[0],T3=xt.res,T4=t4,maxmu=t5v if t5 else None,ep3=max(o[6] for o in out if o[1]) if t6 else None)
    w1_=max(out,key=lambda o:max(o[2],o[3])); w2_=max(out,key=lambda o:o[4])
    val=dict(theta=max(pw.values()),theta0=max(p0.values()),ep=max(o[6] for o in out),C2=max(o[5] for o in out),worst_mu=w1_,worst_s=w2_,theta_full=2*sum(max(o[2],o[3]) for o in out if o[1]))
    return tool,val
def places():
    L=[]
    for r in (20.,6.):
        L+=[('in r=%g %s'%(r,nm),ph,ct,tuple(np.sign(dl))) for nm,ph,ct,dl in x2.cases(r)]+[('out r=%g %s'%(r,nm),ph,ct,tuple(np.sign(dl))) for nm,ph,ct,dl in x4.cases(r)]
    return L
if __name__=='__main__':
    t0=time.time(); f=lambda d:' '.join('%s=%s'%(k,('%.1e'%v if isinstance(v,float) else v)) for k,v in d.items() if v is not None)
    if sys.argv[1]=='T':
        for nm,ph,ct,d in (places()[1],places()[3]):
            for kw in (dict(t5=True),dict(t6=True)):
                tl,v=run_old(ph,ct,4,d,.075,(2*np.pi/24)**2,**kw); print(nm,kw,f(tl),'%.0fs'%(time.time()-t0),flush=True)
        sys.exit()
    W=int(sys.argv[1]); V={}
    for mp in ('trans','kink'):
        for N in (24,72):
            for nm,ph,ct,d in places():
                tl,v=run_old(ph,ct,W,d,1.8/N,(2*np.pi/N)**2 if mp=='kink' else 0.); V['%s N=%d %s'%(mp,N,nm)]=v; print(mp,N,nm,'|',f(tl),'| %.0fs'%(time.time()-t0),flush=True); json.dump(V,open('val_%d.json'%W,'w'),indent=1,default=str)
