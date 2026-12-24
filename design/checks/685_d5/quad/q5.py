import numpy as np
from scipy.optimize import brentq
G,Wt=np.polynomial.legendre.leggauss(10)
def b(t,d):  # cubic B-spline values on cell, local t
    if d==0:return np.array([(1-t)**3,3*t**3-6*t**2+4,-3*t**3+3*t**2+3*t+1,t**3])/6
    if d==1:return np.array([-3*(1-t)**2,9*t*t-12*t,-9*t*t+6*t+3,3*t*t])/6
    return np.array([6*(1-t),18*t-12,-18*t+6,6*t])/6
class Sp:
    def __init__(s,seed,a): s.c=a*np.random.default_rng(seed).uniform(-1,1,(16,16))
    def __call__(s,p,dx=0,dy=0):
        X=p+6.; i,j=np.floor(X).astype(int); u,v=X-[i,j]
        return b(u,dx)@s.c[i:i+4,j:j+4]@b(v,dy)
    def g(s,p): return np.array([s(p,0,1),-s(p,1,0)])
def mid(sp,sig,X):
    u=np.zeros(2)
    for _ in range(100):
        n=sig*sp.g(X+u/2)
        if np.abs(n-u).max()<1e-17: u=n;break
        u=n
    return X+u
CTRL=False
def S(sp,sig,X):
    Y=mid(sp,sig,X);M=(X+Y)/2
    return M[0]*(Y[1]-X[1])+(0 if CTRL else sig*sp(M))
cen=np.array([.13,.21]);R=1.37
class World:
    def __init__(w,a,th): w.p=Sp(3,a);w.q=Sp(8,th)
    def G0(w,X):return mid(w.p,.5,X)
    def G0i(w,Y):return mid(w.p,-.5,Y)
    def G1(w,X):return mid(w.q,1,mid(w.p,1,X))
    def G1i(w,Y):return mid(w.p,-1,mid(w.q,-1,Y))
    def S0(w,X):return S(w.p,.5,X)
    def S1(w,X):return S(w.p,1,X)+S(w.q,1,mid(w.p,1,X))
def edges(c):
    i,j=c;P=np.array([[i,j],[i+1,j],[i+1,j+1],[i,j+1]],float)
    return [(P[k],P[(k+1)%4]) for k in range(4)]
def box(c,k): # 4 signed functions
    return [lambda Z:Z[0]-c[0],lambda Z:c[0]+1-Z[0],lambda Z:Z[1]-c[1],lambda Z:c[1]+1-Z[1]][k]
def disc(X): return R*R-((X-cen)**2).sum()
def W0(t): # primitive of x dy on circle
    return cen[0]*R*np.sin(t)+R*R*(t/2+np.sin(2*t)/4)
def segs(f,T0,T1,conds,n=60):
    ts=np.linspace(T0,T1,n+1);V=np.array([[c(q) for c in conds] for q in map(f,ts)])
    br=[T0,T1]
    for k,c in enumerate(conds):
        for i in range(n):
            if V[i,k]*V[i+1,k]<0: br.append(brentq(lambda t:c(f(t)),ts[i],ts[i+1],xtol=1e-15,rtol=1e-15))
    br=sorted(br)
    return [(a,d) for a,d in zip(br,br[1:]) if d-a>1e-14 and all(c(f((a+d)/2))>0 for c in conds)]
KN=None
def knots(X0):
    w=KN;o=[]
    for sp,sg,X in((w.p,.5,X0),(w.p,1,X0),(w.q,1,mid(w.p,1,X0))): o+=list((X+mid(sp,sg,X))/2)
    return np.array(o)
def gl(f,a,d):
    ts=np.linspace(a,d,25);V=np.array([knots(f(t)[0]) for t in ts]);br=[a,d]
    for k in range(6):
        for i in range(24):
            for m in range(int(np.ceil(min(V[i,k],V[i+1,k]))),int(np.floor(max(V[i,k],V[i+1,k])))+1):
                h=lambda t:knots(f(t)[0])[k]-m
                if h(ts[i])*h(ts[i+1])<0: br.append(brentq(h,ts[i],ts[i+1],xtol=1e-15))
    br=sorted(br);return sum(gl0(lambda t:f(t)[2],l,r,3) for l,r in zip(br,br[1:]) if r-l>1e-14)
def gl0(fxy,a,d,n=60):
    # int x dy by integration of -y dx + xy? use x dy via by-parts free polynomial derivative: per panel Chebyshev fit
    tot=0
    for l,r in zip(np.linspace(a,d,n+1)[:-1],np.linspace(a,d,n+1)[1:]):
        Z=np.array([fxy(l+(r-l)*(1+x)/2) for x in G]);py=np.polynomial.legendre.legfit(G,Z[:,1],9)
        tot+=(Wt*Z[:,0]*np.polynomial.legendre.legval(G,np.polynomial.legendre.legder(py))).sum()
    return tot
def overlap(w,K,Kp,ref=False):
    # work with triples (X0,Y,X)
    inK=[lambda q,f=box(K,k):f(q[1]) for k in range(4)];inKp=[lambda q,f=box(Kp,k):f(q[2]) for k in range(4)]
    inD=[lambda q:disc(q[0])]
    A=0;B=0
    for P,Q in edges(K):
        def f(t):
            Y=P+t*(Q-P);X0=w.G0i(Y);return X0,Y,w.G1(X0)
        for a,d in segs(f,0,1,inKp+inD):
            qa,qd=f(a),f(d);A+=P[0]*(qd[1][1]-qa[1][1]) if P[0]==Q[0] else 0
            A+=(w.S1(qd[0])-w.S0(qd[0]))-(w.S1(qa[0])-w.S0(qa[0]))
            if ref:B+=gl(f,a,d)
    def f(t):
        X0=cen+R*np.array([np.cos(t),np.sin(t)]);return X0,w.G0(X0),w.G1(X0)
    for a,d in segs(f,.1,.1+2*np.pi,inK+inKp,240):
        A+=W0(d)+w.S1(f(d)[0])-W0(a)-w.S1(f(a)[0])
        if ref:B+=gl(f,a,d)
    for P,Q in edges(Kp):
        def f2(t):
            X=P+t*(Q-P);X0=w.G1i(X);return X0,w.G0(X0),X
        for a,d in segs(f2,0,1,inK+inD):
            v=P[0]*(d-a)*(Q-P)[1];A+=v;B+=v
    return A,B
def area(w,K,new):
    Gm,Gi,SS=(w.G1,w.G1i,w.S1) if new else (w.G0,w.G0i,w.S0);A=0
    def f(t):
        X0=cen+R*np.array([np.cos(t),np.sin(t)]);return X0,Gm(X0)
    for a,d in segs(f,.1,.1+2*np.pi,[lambda q,g=box(K,k):g(q[1]) for k in range(4)],240):
        A+=W0(d)+SS(f(d)[0])-W0(a)-SS(f(a)[0])
    for P,Q in edges(K):
        for a,d in segs(lambda t:(Gi(P+t*(Q-P)),),0,1,[lambda q:disc(q[0])]): A+=P[0]*(d-a)*(Q-P)[1]
    return A
# tool row
w0=World(0,0)
def exact(c): # circle∩cell by 1d quadrature with breaks
    from scipy.integrate import quad
    g=lambda x:max(0,min(c[1]+1,cen[1]+np.sqrt(max(0,R*R-(x-cen[0])**2)))-max(c[1],cen[1]-np.sqrt(max(0,R*R-(x-cen[0])**2))))
    br=[cen[0]+s*np.sqrt(max(0,R*R-(y-cen[1])**2)) for y in (c[1],c[1]+1) for s in(1,-1)]+[cen[0]-R,cen[0]+R]
    b_=sorted([c[0],c[0]+1]+[z for z in br if c[0]<z<c[0]+1])
    return sum(quad(g,l,r,epsabs=1e-14,epsrel=1e-13)[0] for l,r in zip(b_,b_[1:]))
cells=[(1,0),(0,1),(1,1),(-1,1),(-2,0)]
print('T',max(abs(area(w0,c,True)-exact(c)) for c in cells))
w=World(.45,.02);KN=w
import sys
PART=sys.argv[1]
g=[(i,j) for i in range(-3,3) for j in range(-3,3)]
print('max disp',max(np.abs(w.G1(X)-X).max() for X in [cen+R*np.array([np.cos(t),np.sin(t)]) for t in np.linspace(0,6.28,60)]))
nb=lambda c:[(c[0]+i,c[1]+j) for i in(-1,0,1) for j in(-1,0,1)]
e1=[];e2=[];store=[]
for c in (cells if PART=='area' else []):
    r=[(overlap(w,c,d,True),d) for d in nb(c)]
    e1+= [abs(x-y) for (x,y),_ in r];e2.append(abs(sum(x for (x,_),_ in r)-area(w,c,False)))
    n=sum(overlap(w,d,c)[0] for d in nb(c));e2.append(abs(n-area(w,c,True)))
    print(c,'area',area(w,c,False),area(w,c,True),'nonzero',sum(abs(x)>1e-12 for (x,_),_ in r),'err',max(e1[-9:]),e2[-2:],flush=True)
CTRL=PART=='area'
if PART=='area':print('ctrl',max(abs(np.subtract(*overlap(w,(1,0),d,True))) for d in nb((1,0))));CTRL=False
# flux row
def Vs(s,X1):
    X0=mid(w.p,-s,X1);M=(X0+X1)/2;p=w.p
    H=np.array([[p(M,1,1),p(M,0,2)],[-p(M,2,0),-p(M,1,1)]])
    return np.linalg.solve(np.eye(2)-s/2*H,p.g(M))
def wet(s,P,Q): return segs(lambda t:(mid(w.p,-s,P+t*(Q-P)),),0,1,[lambda q:disc(q[0])],24)
def prim(s,X,vert):
    X0=mid(w.p,-s,X);t=np.arctan2(*(X0-cen)[::-1]);t=(t-T0)%(2*np.pi)+T0
    return S(w.p,s,X0)+W0(t)-(X[0]*X[1] if vert else 0)
def Hs(s,X): X0=mid(w.p,-s,X);return w.p((X0+X)/2)
T0=0
def flux(P,Q):
    global T0
    vert=P[0]==Q[0]
    # breakpoints in s: endpoint wetness changes
    ss=np.linspace(.5,1,41);br=[.5,1.]
    for E in(P,Q):
        h=lambda s:disc(mid(w.p,-s,E))
        for l,r in zip(ss,ss[1:]):
            if h(l)*h(r)<0:br.append(brentq(h,l,r,xtol=1e-15))
    br=sorted(br);C=D=0;n=np.array([(Q-P)[1],-(Q-P)[0]])
    for l,r in zip(br,br[1:]):
        sg=wet((l+r)/2,P,Q)
        for m,(a,d) in enumerate(sg):
            for end,sgn in((a,-1),(d,1)):
                if end in(0.,1.):
                    E=P+end*(Q-P)
                    for x0,x1 in zip(np.linspace(l,r,81),np.linspace(l,r,81)[1:]): C+=sgn*(x1-x0)/2*sum(k*Hs((x0+x1+(x1-x0)*x)/2,E) for x,k in zip(G,Wt))
                else:
                    e=1e-13
                    def pos(s):
                        A=wet(s,P,Q)
                        z=[y for q in A for y in q if y not in(0.,1.)]
                        zz=z+[0.,1.]; return P+min(zz,key=lambda y:abs(y-ref))*(Q-P)
                    # track from the middle
                    out=[]
                    for tgt in(l,r):
                        ref=end
                        for s in np.linspace((l+r)/2,tgt,15)[1:]:
                            X=pos(s);ref=(X-P)@(Q-P)
                        out.append(X)
                    X0=mid(w.p,-(l+r)/2,P+end*(Q-P));t=np.arctan2(*(X0-cen)[::-1]);T0=t-np.pi
                    C+=sgn*(prim(r,out[1],vert)-prim(l,out[0],vert))
        for x0,x1 in zip(np.linspace(l,r,17),np.linspace(l,r,17)[1:]):
            for x,k in zip(G,Wt):
                s=(x0+x1+(x1-x0)*x)/2
                for a,d in wet(s,P,Q):
                    for y0,y1 in zip(np.linspace(a,d,9),np.linspace(a,d,9)[1:]):
                        D+=(x1-x0)/2*k*(y1-y0)/2*sum(kk*(Vs(s,P+(y0+y1+(y1-y0)*z)/2*(Q-P))@n) for z,kk in zip(G,Wt))
    return C,D,len(br)-2
if PART=='area':sys.exit()
R=np.linalg.norm(mid(w.p,-.7437,np.array([1.,1.]))-cen);print('R',R)
def ar(s,c):
    A=0;f=lambda t:(mid(w.p,s,cen+R*np.array([np.cos(t),np.sin(t)])),cen+R*np.array([np.cos(t),np.sin(t)]))
    for a,d in segs(f,.1,.1+2*np.pi,[lambda q,h=box(c,k):h(q[0]) for k in range(4)],240): A+=W0(d)+S(w.p,s,f(d)[1])-W0(a)-S(w.p,s,f(a)[1])
    for P,Q in edges(c):
        for a,d in wet(s,P,Q):A+=P[0]*(d-a)*(Q-P)[1]
    return A
for c in[(1,1),(0,0)]:
    tot=0
    for P,Q in edges(c):
        C,D,x=flux(P,Q);tot+=C;print(c,P,Q,'cross',x,'M',round(D,6),'err',abs(C-D),flush=True)
    a,b_=ar(.5,c),ar(1,c);print('cell',c,a,b_,'balance',b_-a+tot,flush=True)
