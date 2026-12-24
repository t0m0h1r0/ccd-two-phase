import numpy as np
from numpy.polynomial.legendre import leggauss
tau=.25
class P:
    def __init__(s,k): s.k=k
    def f(s,x,y):
        k=s.k; return np.sin(1.3*x+.4*k)*np.cos(.9*y-.2)+.3*x*y+.5*y-.2*k*x+.1*np.sin(x-2*y)
    def g(s,x,y):
        k=s.k
        return (1.3*np.cos(1.3*x+.4*k)*np.cos(.9*y-.2)+.3*y-.2*k+.1*np.cos(x-2*y),
                -.9*np.sin(1.3*x+.4*k)*np.sin(.9*y-.2)+.3*x+.5-.2*np.cos(x-2*y))
def step(p,x0,y0,sg):
    x,y=x0+0.,y0+0.
    for _ in range(200):
        gx,gy=p.g((x0+x)/2,(y0+y)/2); xn=x0+sg*gy; yn=y0-sg*gx
        d=np.max(abs(xn-x)+abs(yn-y)); x,y=xn,yn
        if d<1e-16: break
    return x,y
def S(p,x0,y0,sg):
    x,y=step(p,x0,y0,sg); mx,my=(x0+x)/2,(y0+y)/2
    return mx*(y-y0)+sg*p.f(mx,my)
g40,w40=leggauss(40)
def lineint(p,a,b,sg):   # int x1 dy1 along image of segment, derivative by solving tangent map
    t=(g40+1)/2; x0=a[0]+(b[0]-a[0])*t; y0=a[1]+(b[1]-a[1])*t
    return integ(p,x0,y0,(b[0]-a[0])*np.ones(40),(b[1]-a[1])*np.ones(40),sg,w40/2)
def hess(p,x,y):
    k=p.k; a=1.3*x+.4*k; b=.9*y-.2; c=x-2*y
    return (-1.69*np.sin(a)*np.cos(b)-.1*np.sin(c), -1.17*np.cos(a)*np.sin(b)+.3+.2*np.sin(c), -.81*np.sin(a)*np.cos(b)-.4*np.sin(c))
def integ(p,x0,y0,dx,dy,sg,w):
    x,y=step(p,x0,y0,sg); hxx,hxy,hyy=hess(p,(x+x0)/2,(y+y0)/2); q=sg/2
    A=np.array([[q*hxy,q*hyy],[-q*hxx,-q*hxy]])
    rx=dx+A[0,0]*dx+A[0,1]*dy; ry=dy+A[1,0]*dx+A[1,1]*dy
    a,b,c,d=1-A[0,0],-A[0,1],-A[1,0],1-A[1,1]; D=a*d-b*c
    dy1=(a*ry-c*rx)/D
    return np.sum(w*x*dy1)
print('(1)')
for k in (0,1):
    p=P(k); s=.7; x0,y0=np.array([.3]),np.array([.6]); e=1e-5
    xp,yp=step(p,x0,y0,(s+e)*tau); xm,ym=step(p,x0,y0,(s-e)*tau); v=((xp-xm)/2/e,(yp-ym)/2/e)
    X,Y=step(p,x0,y0,s*tau)
    def H(X,Y):  # inverse map = step with -sigma ; midpoint is shared
        a,b=step(p,X,Y,-s*tau); return tau*p.f((a+X)/2,(b+Y)/2)
    w=((H(X,Y+e)-H(X,Y-e))/2/e,-(H(X+e,Y)-H(X-e,Y))/2/e); print(k,abs(v[0]-w[0])[0],abs(v[1]-w[1])[0])
print('(2)')
for k in (0,1):
    p=P(k); c=[(0,0),(1,0),(1,1),(0,1)]; mx=0
    for i in range(4):
        a,b=map(np.array,(c[i],c[(i+1)%4])); a=a*1.;b=b*1.
        cl=S(p,a[0],a[1],tau)*1-0; q=(S(p,*b,tau)-S(p,*a,tau))+(a[0]+b[0])/2*(b[1]-a[1])
        mx=max(mx,abs(q-lineint(p,a,b,tau)))
    print(k,mx)
# (3) circle R=5, phase inside; W0 = int x0 dy0
R=5.
def run(name,x00,yc):
    cx=x00-R
    X0=lambda t:(cx+R*np.cos(t),yc+R*np.sin(t))
    W0=lambda t:cx*R*np.sin(t)+R*R*(t/2+np.sin(2*t)/4)
    p=P(0)
    def pos(t,s): return step(p,*X0(t),s*tau)
    def bis(F,a,b):
        fa=F(a)
        assert fa*F(b)<0,(a,b,fa,F(b))
        for _ in range(100):
            m=(a+b)/2
            if (F(m)>0)==(fa>0): a=m
            else: b=m
        return (a+b)/2
    hor=lambda c,s:bis(lambda t:pos(t,s)[1]-c,-.6,.6)
    def ver(c,s):  # crossing with x=c, upper side
        return bis(lambda t:pos(t,s)[0]-c,hor(.0,s),hor(1.,s))
    def area(s): # cell [0,1]^2 inside phase, ccw line integral of x dy
        tb,tt=hor(0.,s),hor(1.,s); xt=pos(tt,s)[0]; xb=pos(tb,s)[0]
        assert 0<xb<1
        t2=tt if xt<1 else ver(1.,s)
        T=(g40+1)/2*(t2-tb)+tb
        x0,y0=X0(T); arc=integ(p,x0,y0,-R*np.sin(T),R*np.cos(T),s*tau,w40/2*(t2-tb))
        # B: after the crossing leaves the cell through x=1, corner (1,1) is dry/wet by orientation
        if xt<1: return arc
        return arc+1.*(1-pos(t2,s)[1])
    Sg=lambda t,s:S(p,*X0(t),s*tau)
    Gh=lambda c,a,b:(Sg(hor(c,b),b)+W0(hor(c,b)))-(Sg(hor(c,a),a)+W0(hor(c,a)))
    def Gv(c,a,b):
        f=lambda s:(lambda t:Sg(t,s)+W0(t)-c*pos(t,s)[1])(ver(c,s)); return f(b)-f(a)
    top=lambda s:pos(hor(1.,s),s)[0]-1
    ev=None
    if top(0.)*top(1.)<0: ev=bis(top,0.,1.)
    Gb=Gh(0.,0.,1.)
    if ev is None: Gt=Gh(1.,0.,1.) if top(0.)<0 else Gv(1.,0.,1.)
    elif top(0.)<0: Gt=Gh(1.,0.,ev)+corner(p,Gv,ev,1.,pos,hor,ver,Sg,W0)
    else: Gt=-corner(p,Gv,ev,0.,pos,hor,ver,Sg,W0)+Gh(1.,ev,1.)
    dA=area(1.)-area(0.)
    Hq=lambda t,s:(lambda a:tau*p.f((a[0]+X0(t)[0])/2,(a[1]+X0(t)[1])/2))(pos(t,s))
    out=0
    for n in (3,10):
        g,w=leggauss(n); r=0
        for u,ww in zip((g+1)/2,w/2):
            t=hor(1.,u) if top(u)<0 else ver(1.,u)
            r+=ww*(Hq(hor(0.,u),u)-Hq(t,u))
        print(name,'  s-Gauss',n,'resid',dA+r)
    print(name,'event',ev,'dA',dA,'closed resid',dA+Gb-Gt)
def corner(p,Gv,ev,b,pos,hor,ver,Sg,W0):
    te=hor(1.,ev); f=lambda t,s:Sg(t,s)+W0(t)-1.*pos(t,s)[1]
    return f(ver(1.,b),b)-f(te,ev)
print('(3)'); run('A',.35,.4); run('B',float(__import__('sys').argv[1]),float(__import__('sys').argv[2]))
