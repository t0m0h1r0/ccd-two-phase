import sys; sys.path[:0]=['../old','../xt','../pk']
import x4; from x4 import *; import x2
def bfun(D,d0,c):   # C1, second derivative +-c, kinks at x = int - D d0/2
    def b(x):
        t=(np.asarray(x,float)+D*d0/2)%2.; u=t%1.; return D*c/2*(u*u-u)*np.where(t<1,1.,-1.)
    return b
def gam(t): t=np.asarray(t,float)%2.; t=np.where(t>=2.,0.,t); u=t%1.; return np.where(t<1,1.,-1.)*(4*u**3-6*u*u+1)
def dgam(t): t=np.asarray(t,float)%2.; u=t%1.; return np.where(t<1,1.,-1.)*(12*u*u-12*u)
class Gen:
    """previous map from a generating function G(x',y)=D c/24 g(x'-D e0/2) g(y+D e1/2): y'=y+D e1+G_x', dx'dy'=(1+G_x'y)dx'dy (area preserving, first-order, C1 velocity with jumps of the second derivative 2cD)"""
    def __init__(s,D,e0,e1,c): s.a=D*c/24; s.p=D*e0/2; s.q=D*e1/2; s.t=D*e1
    def fwd(s,X,y): return y+s.t+s.a*dgam(X-s.p)*gam(y+s.q)
    def jac(s,X,y): return 1+s.a*dgam(X-s.p)*dgam(y+s.q)
    def inv(s,X,Y):
        y=Y-s.t
        for _ in range(30): y=Y-s.t-s.a*dgam(X-s.p)*gam(y+s.q)
        return y
def rule(ph,K,cx_,cy_,off,n,tr=None):
    """iterated Gauss, outer x: cell K cut by phase, by x in cx_, by y = c + off(x) for c in cy_."""
    i,k=K; X0,Y0=ph.c; R=ph.r; off_=off if tr is None else None; offs=[(c,(off if tr is None else (lambda x,c=c: tr.fwd(x,c)-c))) for c in sorted(cy_)]; br=[float(i),i+1.]+[x for x in cx_]+[X0-R,X0+R]
    for c,o in [(k,None),(k+1,None)]+offs:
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
        cv=[np.full(n,float(k))]+[c+o(x) for c,o in offs]+[np.full(n,k+1.)]
        cv=[np.clip(v,k,k+1) for v in cv]; bands=[(Y0-s_,Y0+s_)] if ph.inn else [(np.full(n,-1e9),np.where(ins,Y0-s_,Y0)),(np.where(ins,Y0+s_,Y0),np.full(n,1e9))]
        if ph.inn: bands=[(np.where(ins,bands[0][0],0),np.where(ins,bands[0][1],-1))]
        for lo,hi in bands:
            for u,v in zip(cv[:-1],cv[1:]):
                p=np.maximum(u,lo); q=np.minimum(v,hi); l=np.maximum(q-p,0.)
                if l.max()<=0: continue
                xx=np.repeat(x,n)
                if tr is None: yy=(p[:,None]+l[:,None]*g).ravel(); ww_=((b-a)*w[:,None]*l[:,None]*w).ravel()
                else:
                    p_,q_=tr.inv(x,p),tr.inv(x,p+l); y0=(p_[:,None]+(q_-p_)[:,None]*g).ravel(); yy=tr.fwd(xx,y0); ww_=((b-a)*w[:,None]*(q_-p_)[:,None]*w).ravel()*tr.jac(xx,y0)
                X.append(xx); Y.append(yy); W.append(ww_)
    if not X: return None
    X,Y,W=map(np.concatenate,(X,Y,W)); m=W>0; return X[m],Y[m],W[m]
from numpy.polynomial import legendre as Lg
def leg(t,n): return np.stack([Lg.legval(2*t-1,np.eye(n)[j])*np.sqrt(2*j+1) for j in range(n)],1)
def epK(ra,rb,K):
    wa,wb=ra[2],rb[2]*(ra[2].sum()/rb[2].sum()); r=0
    for nx,ny in ((6,5),(5,6)):
        f=lambda q:(leg(q[0]-K[0],nx)[:,:,None]*leg(q[1]-K[1],ny)[:,None,:]).reshape(len(q[0]),-1)
        u,z=f(ra),f(rb); r=max(r,np.abs(np.linalg.eigvalsh((u.T*wa)@u-(z.T*wb)@z)).max())
    return r
from p1 import rule1
from o3 import places
BC=True; CUTF=False; SEE=[]; USED=set()
def swap(ph): return Ph((ph.c[1],ph.c[0]),ph.r,ph.inn)
from tile import Tile
FORM='mix'; RC={}
def rules(ph,K,vel,full_only=False):
    """(old rule = carried pieces of the previous step, overlap rule), both blended (or one-direction); orientation by the normal"""
    xm,ym=K[0]+.5-ph.c[0],K[1]+.5-ph.c[1]; sw=abs(xm)>abs(ym); p=swap(ph) if sw else ph; k=(K[1],K[0]) if sw else K; v=vel.swap() if sw else vel
    band=not all(ph.full(K[0]+a,K[1]+b_) for a in (-1,0,1) for b_ in (-1,0,1)); f=lambda r:None if r is None else ((r[1],r[0],r[2]) if sw else r)
    if K not in RC: RC[K]=(f(Tile(p,k,DD,v,'new',band).rule(0,FORM)),f(Tile(p,k,DD,v,'old',band).rule(0,FORM)))
    return RC[K]
DD=0.
def run_old(ph,ctr,W,vel,D,sel=None,t5=False,t6=False):
    global DD; DD=D; RC.clear(); drop=[0,1.,0.]; top=ph.c[1]+ph.r; vert=abs(ph.c[0]-.5)<1e-9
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
    g1,w1=gl(6); g1=(g1+1)/2; w1=w1/2; hx=np.repeat(g1,6);hy=np.tile(g1,6);hw=np.repeat(w1,6)*np.tile(w1,6); sq=np.sqrt(hw)[:,None]; Cc={}
    def full(q0):
        if q0 not in Cc: x,y=q0[0]+hx,q0[1]+hy; u,v=basis(q0,x,y); M=TC(q0); Cc[q0]=(x,y,u@M[:30]*sq,v@M[30:]*sq)
        return Cc[q0]
    Ac={}
    def act(q0):
        if q0 not in Ac:
            r=rules(ph,q0,vel); wo=r[1][2]*(r[0][2].sum()/r[1][2].sum()); u,v=basis(q0,r[1][0],r[1][1]); M=TC(q0); m=mono(r[1][0],r[1][1],c0); Ac[q0]=((m.T*wo)@m,((m.T*wo)@u)@M[:30],((m.T*wo)@v)@M[30:])
        return Ac[q0]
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
        R_=rules(ph,K,vel)
        if R_[0] is None or R_[1] is None: continue
        ra,rb=R_
        if t5: rb=ra
        ref=ph.pts(*K,0.) if not ph.full(*K) else None; area=ref[2].sum() if ref is not None else 1.
        t1=max(t1,abs(ra[2].sum()-area),abs(rb[2].sum()-area)); wa,wb=ra[2],rb[2]*(ra[2].sum()/rb[2].sum())
        F=[full(q) for q in P]
        if np.abs(TC(K)).max()==0: continue
        if max(np.abs(f[2+q]).max() for f in F for q in (0,1))==0: t4=np.inf; continue
        ws=[1. if BC else wt(q) for q in P]; band=not all(s.full(K[0]+a,K[1]+b) for a in (-1,0,1) for b in (-1,0,1)); rec=[K,band]
        for form,Ph_ in (('eta',lambda x,y:(x,y)),):
            mp=[mono(*Ph_(f[0],f[1]),c0)*sq for f in F]
            Q,Rq=np.linalg.qr(np.vstack(mp)); A=[np.vstack([f[2+q] for f in F]) for q in (0,1)]; A=np.vstack([a-Q@(Q.T@a) for a in A])
            AG=[act(q) for q in P]; Hw=sum(a[0] for a in AG); Lw=np.linalg.inv(np.linalg.cholesky(Hw)); Zw=[Lw@sum(a[1+q] for a in AG) for q in (0,1)]
            _,S,V=np.linalg.svd(np.linalg.qr(A)[1]); kp=S>S[0]*1e-10; Xk=V[kp].T/S[kp]; nl=V[~kp].T; drop[0]=max(drop[0],int((~kp).sum())); drop[1]=min(drop[1],float(S[kp][-1]/S[0])); drop[2]=max(drop[2],float(S[~kp][0]/S[0]) if (~kp).any() else 0.)
            def vals(r_,X_):
                u,v=basis(K,r_[0],r_[1]); M=TC(K); q=mono(*Ph_(r_[0],r_[1]),c0)@Lw.T; return u,v,q,[u@(M[:30]@X_)-q@(Zw[0]@X_),v@(M[30:]@X_)-q@(Zw[1]@X_)]
            ua,va,qa,Ra=vals(ra,Xk); ub,vb,qb,Rb=vals(rb,Xk)
            N=sum((r_.T*wa)@r_ for r_ in Ra)-sum((r_.T*wb)@r_ for r_ in Rb); m1=max(0.,-np.linalg.eigvalsh((N+N.T)/2)[0])
            m2=np.linalg.norm(np.vstack([(qa.T*wa)@r_ for r_ in Ra])-np.vstack([(qb.T*wb)@r_ for r_ in Rb]),2)
            E=(qa.T*wa)@qa-(qb.T*wb)@qb; sK=np.linalg.norm(E[:,1:]); C2=np.linalg.eigvalsh(sum((r_.T*wa)@r_ for r_ in Ra))[-1]
            if form=='eta':
                ep=epK(ra,rb,K)
                if nl.shape[1]: t4=max(t4,np.sqrt(sum((r_**2).sum() for r_ in vals(ra,nl)[3])/len(wa))/max(1.,np.abs(TC(K)).max()))
            t5v=max(t5v,m1,m2,sK); rec+=[max(m1,m2),sK,C2]
            for q,w in zip(P,ws):
                pw[form,q]=pw.get((form,q),0.)+2*max(m1,m2)
                if w>0: p0[form,q]=p0.get((form,q),0.)+2*sK
        USED.add(K); out.append(rec+[ep,area])
    tool=dict(drop=drop,n=n,K=len(out),T1=t1,T2=t2[0],T3=xt.res,T4=t4,maxmu=t5v if t5 else None,epb=max(o[5] for o in out if o[1]),epc=max(o[5] for o in out if not s.full(*o[0])))
    isv=lambda K:vert and abs(K[0]+.5-ph.c[0])<=3.5 and K[1]+1.5>top-1.5
    def reg(o_): return 'inner' if not o_[1] else ('vertex' if isv(o_[0]) else 'band')
    val={r:dict(mu=max([x[2] for x in out if reg(x)==r] or [0]),s=max([x[3] for x in out if reg(x)==r] or [0]),eps=max([x[5] for x in out if reg(x)==r] or [0])) for r in ('inner','band','vertex')}
    val.update(theta=max(v for q,v in pw.items()),theta0=max(v for q,v in p0.items()),C2=max(x[4] for x in out),worst=max(out,key=lambda x:x[2]))
    return tool,val


