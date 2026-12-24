import numpy as np, sys, itertools
from fractions import Fraction
from math import comb
D=.0092
g6,w6=np.polynomial.legendre.leggauss(6);g6=(g6+1)/2;w6=w6/2
g12,w12=np.polynomial.legendre.leggauss(12);g12=(g12+1)/2;w12=w12/2
def B(t):  # 6 weights on cell for nodes i-2..i+3 and derivative
    f=lambda x,p:sum((-1)**k*comb(6,k)*np.maximum(x+3-k,0)**p for k in range(7))
    s=np.array([f(t-(a-2),5)/120 for a in range(6)]).T; d=np.array([f(t-(a-2),4)/24 for a in range(6)]).T; return s,d
def rows(tx,ty): # velocity rows (2n x 36), local coords
    a,da=B(tx);b,db=B(ty); u=(a[:,:,None]*db[:,None,:]).reshape(len(tx),36); v=-(da[:,:,None]*b[:,None,:]).reshape(len(tx),36); return u,v
class Ph:
    def __init__(s,c,r,inn): s.c=c;s.r=r;s.inn=inn
    def full(s,i,k,off=0):
        cx,cy=s.c
        fx=max(abs(i-cx),abs(i+1-cx));fy=max(abs(k-cy),abs(k+1-cy)); nx=max(i-cx,cx-i-1,0);ny=max(k-cy,cy-k-1,0)
        return np.hypot(fx,fy)<=s.r+off if s.inn else np.hypot(nx,ny)>=s.r-off
    def meets(s,i,k,off=0):
        cx,cy=s.c
        fx=max(abs(i-cx),abs(i+1-cx));fy=max(abs(k-cy),abs(k+1-cy)); nx=max(i-cx,cx-i-1,0);ny=max(k-cy,cy-k-1,0)
        return np.hypot(nx,ny)<s.r+off if s.inn else np.hypot(fx,fy)>s.r-off
    def pts(s,i,k,off): # quadrature of cell ∩ phase (phase grown by off)
        cx,cy=s.c; R=s.r+off if s.inn else s.r-off
        xm,ym=i+.5-cx,k+.5-cy; sw=abs(xm)>abs(ym)
        if sw: (i,k,cx,cy)=(k,i,cy,cx)
        br=[i,i+1]
        for v in (cx-R,cx+R): br.append(v)
        for yy in (k,k+1):
            q=R*R-(yy-cy)**2
            if q>0: br+= [cx-q**.5,cx+q**.5]
        br=sorted(b for b in set(br) if i<=b<=i+1); X=[];Y=[];W=[]
        for a,b in zip(br[:-1],br[1:]):
            if b-a<1e-14: continue
            for g,w in zip(g12,w12):
                x=a+(b-a)*g; q=R*R-(x-cx)**2; lo,hi=(cy-q**.5,cy+q**.5) if q>0 else (cy,cy)
                seg=[(max(k,lo),min(k+1,hi))] if s.inn else [(k,min(k+1,lo)),(max(k,hi),k+1)]
                if not s.inn and q<=0: seg=[(k,k+1)]
                for p,z in seg:
                    if z-p>0: X.append(x+0*g12);Y.append(p+(z-p)*g12);W.append((b-a)*w*(z-p)*w12)
        if not X: return None
        X,Y,W=map(np.concatenate,(X,Y,W)); return (Y,X,W) if sw else (X,Y,W)
LAM=[1,63,321,1023,3000,8000]
def lag(t):
    o=[]
    for k in range(6):
        v=Fraction(1)
        for m in range(6):
            if m!=k: v*=Fraction(t-m,k-m)
        o.append(float(v))
    return np.array(o)
LG={t:lag(t) for t in range(-6,12)}
dist=lambda j,l:0 if l<=j<=l+5 else (l-j if j<l else j-l-5)
class Sp:
    def __init__(s,ph): s.ph=ph;s.f={};s.i={};s.t={}
    def full(s,a,b):
        if (a,b) not in s.f: s.f[a,b]=s.ph.full(a,b)
        return s.f[a,b]
    def inner(s,j):
        if j not in s.i: s.i[j]=any(s.full(j[0]+a,j[1]+b) for a in range(-3,3) for b in range(-3,3))
        return s.i[j]
    def tie(s,j):
        if j in s.t: return s.t[j]
        best=None
        for lx in range(j[0]-8,j[0]+4):
            for ly in range(j[1]-8,j[1]+4):
                dx,dy=dist(j[0],lx),dist(j[1],ly); key=(LAM[dx]*LAM[dy],dx+dy,lx,ly)
                if best and key>=best: continue
                if all(s.inner((lx+a,ly+b)) for a in range(6) for b in range(6)): best=key
        if best is None: r=None
        else:
            _,_,lx,ly=best; e=np.outer(LG[j[0]-lx],LG[j[1]-ly]); r=[((lx+a,ly+b),e[a,b]) for a in range(6) for b in range(6)]
        s.t[j]=r; return r
tx=np.repeat(g6,6);ty=np.tile(g6,6);ww=np.sqrt(np.repeat(w6,6)*np.tile(w6,6))
U,V=rows(tx,ty); RF=np.linalg.qr(np.vstack([U*ww[:,None],V*ww[:,None]]))[1]
def cellrows(q,i,k):
    x,y,w=q; u,v=rows(x-i,y-k); w=np.sqrt(w)[:,None]; return np.vstack([u*w,v*w])
def analyse(ph,K,d):
    s=Sp(ph); i,k=K; nodes=[(i+a-2,k+b-2) for a in range(6) for b in range(6)]
    P=[(i+a,k+b) for a in range(-d,d+1) for b in range(-d,d+1) if s.full(i+a,k+b)]
    idx={}
    def col(j): return idx.setdefault(j,len(idx))
    ent=[]; 
    for m,j in enumerate(nodes):
        if s.inner(j): ent.append((m,col(j),1.))
        else:
            t=s.tie(j)
            if t is None: return 'notie'
            for jj,e in t: ent.append((m,col(jj),e))
    need=len(idx); blk=[]
    for c in P:
        q=None
        near=not ph.full(*c,off=-D)
        A=RF
        if near: A=np.linalg.qr(cellrows(ph.pts(*c,-D),*c))[1]
        blk.append((A,[col((c[0]+a-2,c[1]+b-2)) for a in range(6) for b in range(6)]))
    if not P: return np.inf
    n=len(idx); AP=np.zeros((36*len(P),n))
    for z,(A,cc) in enumerate(blk): AP[36*z:36*z+len(A),cc]=A
    q=ph.pts(i,k,D); 
    if q is None: return 0.
    T=np.zeros((36,n)); 
    for m,c,e in ent: T[m,c]+=e
    AK=cellrows(q,i,k)@T
    Ur,S,Vt=np.linalg.svd(AP,full_matrices=False) if AP.shape[0]>=n else np.linalg.svd(AP,full_matrices=True)
    r=(S>S[0]*1e-13).sum(); null=n-r
    X=(AK@Vt[:r].T)/S[:r]
    if null>1 and np.linalg.norm(AK@Vt[r:].T)>1e-7*np.linalg.norm(AK): return np.inf
    return float(np.linalg.norm(X,2)**2)
def block(ph,K,m):
    i,k=K
    for R in range(0,12):
        for a in range(-R-m,R+1):
            for b in range(-R-m,R+1):
                if max(abs(a),abs(a+m-1),abs(b),abs(b+m-1))<=R and all(ph.full(i+a+p,k+b+q,-D) for p in range(m) for q in range(m)): return R
    return 99
def cuts(ph):
    R=int(ph.r)+3; o=[int(np.floor(ph.c[0])),int(np.floor(ph.c[1]))]
    return [(o[0]+a,o[1]+b) for a in range(-R,R+1) for b in range(-R,R+1) if ph.meets(o[0]+a,o[1]+b) and not ph.full(o[0]+a,o[1]+b)]
