import numpy as np
from scipy.optimize import brentq
def P(kind):
    base=lambda x,y:(.3*np.sin(1.3*x+.4)*np.cos(1.1*y-.2)+.1*x*x*y, .39*np.cos(1.3*x+.4)*np.cos(1.1*y-.2)+.2*x*y, -.33*np.sin(1.3*x+.4)*np.sin(1.1*y-.2)+.1*x*x)
    if kind=="L": return base
    def f(x,y):                      # smooth step/bump in x+2 around the point (1,0): bump g=e*b(q), q=((x-1)^2+y^2)/.25 ; compact support
        p,px,py=base(x,y); q=((x-1)**2+y*y)/.16; i=q<1; qq=np.where(i,q,0.); b=np.where(i,(1-qq)**6,0); db=np.where(i,-6*(1-qq)**5,0); e=.2; return p+e*b,px+e*db*2*(x-1)/.16,py+e*db*2*y/.16
    return f
def flow(f,x,y,t):
    X,Y=x,y
    for _ in range(200):
        _,a,b=f((x+X)/2,(y+Y)/2); Xn,Yn=x+t*b,y-t*a      # u=psi_y, v=-psi_x
        d=np.max(np.abs(Xn-X)+np.abs(Yn-Y)); X,Y=Xn,Yn
        if d<1e-16: break
    return X,Y
gc=lambda q:(np.cos(q)*(1+.1*np.cos(3*q)),np.sin(q)*(1+.1*np.cos(3*q)))
def foot(f,t,th):
    def F(q): X,Y=flow(f,*gc(q),t); return np.angle((X+1j*Y)*np.exp(-1j*th))
    return brentq(F,th-.4,th+.4,xtol=1e-15,rtol=1e-15)
g,w=np.polynomial.legendre.leggauss(16); g=(g+1)/2; w=w/2
def area(f,t,a,b,n=48):             # area of the image in the sector [a,b]: 1/2 int r^2 dtheta, panels
    e=np.linspace(a,b,n+1); s=0
    for i in range(n):
        for gi,wi in zip(g,w): th=e[i]+(e[i+1]-e[i])*gi; X,Y=flow(f,*gc(foot(f,t,th)),t); s+=wi*(e[i+1]-e[i])*(X*X+Y*Y)/2
    return s
def Psi(f,t,th,arr=False):          # tau int_0^1 psi(mid_s) ds at the ray; exact family s*t
    o=0
    for gi,wi in zip(g,w):
        q=foot(f,gi*t,th); x,y=gc(q); X,Y=flow(f,x,y,gi*t); o+=wi*t*(f(X,Y)[0] if arr else f((x+X)/2,(y+Y)/2)[0])
    return o
L,H=P("L"),P("H"); a,b=.9,2.0
for t in (.05,.1):
    l=area(L,t,a,b)-area(L,0.,a,b); print("tau",t,"area change",l,"psi diff - it",Psi(L,t,b)-Psi(L,t,a)-l,"control",Psi(L,t,b,True)-Psi(L,t,a,True)-l)
    for r in (-1.0,-.8,-.2,.1,.3,.8,1.0): print("   ray",r,"E_H-E_L",Psi(H,t,r)-Psi(L,t,r))
    l1=area(H,t,.1,.9,96)-area(L,t,.1,.9,96); print("   window [.1,.9] area(H)-area(L)",l1,"minus psi diff",l1-((Psi(H,t,.9)-Psi(L,t,.9))-(Psi(H,t,.1)-Psi(L,t,.1))))
