from mpmath import mp,mpf,sin,cos,log,quad
import mpmath as m
mp.dps=40
import numpy as np
xg,wg=np.polynomial.legendre.leggauss(16)
G=[(r,2/((1-r*r)*m.diff(lambda t:m.legendre(16,t),r)**2)) for r in [m.findroot(lambda t:m.legendre(16,t),mpf(float(a))) for a in xg]]
def uw(x,y): return (sin(x+mpf('.3'))*cos(2*y)+mpf('.4'), -cos(x+mpf('.3'))*sin(2*y)/2+mpf('.3'))
def ue(h):
    return lambda x,y:(h**3*sin((x-mpf('.7'))/h+mpf('.3'))*cos(2*(y-mpf('.5'))/h+mpf('.2')), -h**3*cos((x-mpf('.7'))/h+mpf('.3'))*sin(2*(y-mpf('.5'))/h+mpf('.2'))/2)
def Phi(X,Y,u,tau):
    x,y=X,Y
    for _ in range(30):
        a=u((X+x)/2,(Y+y)/2); x,y=X+tau*a[0],Y+tau*a[1]
    return x,y
F=lambda x,y:2*x-cos(x)*cos(y)     # dF/dx=y
def edge(P0,P1,u,tau):
    # t in[-1,1]
    f=lambda t:Phi(P0[0]+(P1[0]-P0[0])*(1+t)/2,P0[1]+(P1[1]-P0[1])*(1+t)/2,u,tau)
    a=f(mpf(-1));b=f(mpf(1));v=[f(t) for t,_ in G]
    def coef(k):
        M0=sum(w*q[k] for (t,w),q in zip(G,v))/2; M1=sum(w*t*q[k] for (t,w),q in zip(G,v))*3/2
        c0=(a[k]+b[k])/2;c1=(b[k]-a[k])/2
        # base + A(1-t^2)+B t(1-t^2): mean of (1-t^2)=2/3 ; 3/2∫t^2(1-t^2)=3/2*4/15=2/5
        return c0,c1,(M0-c0)*3/2,(M1-c1)*5/2
    cx,cy=coef(0),coef(1)
    # true: derivative via Legendre interpolation
    D=[m.diff(f_c,t) for t in [] for f_c in []]
    def integ(cx,cy):
        s=0
        for t,w in G:
            g=lambda c:c[0]+c[1]*t+c[2]*(1-t*t)+c[3]*t*(1-t*t)
            dg=c=cy[1]-2*t*cy[2]+cy[3]*(1-3*t*t)
            s+=w*F(g(cx),g(cy))*dg
        return s
    tr=0
    e=mpf(10)**-12
    for t,w in G:
        q=f(t); dy=(f(t+e)[1]-f(t-e)[1])/(2*e); tr+=w*F(*q)*dy
    z=mpf(0)
    return [integ((cx[0],cx[1],z,z),(cy[0],cy[1],z,z))-tr,integ((*cx[:3],z),(*cy[:3],z))-tr,integ(cx,cy)-tr]
def run(kind):
    prev=None
    for n in (4,8,16,32):
        h=mpf(1)/n;tau=h*h
        if kind=='w': u=uw;x0,y0=mpf('.7'),mpf('.5');sc=tau
        else: u=ue(h);x0,y0=mpf('.7'),mpf('.5');sc=tau*h**3
        c=[(x0,y0),(x0+h,y0),(x0+h,y0+h),(x0,y0+h)]
        E=[edge(c[i],c[(i+1)%4],u,tau) for i in range(4)]
        one=[abs(E[1][k])/h**2/sc for k in range(3)]; cell=[abs(sum(e[k] for e in E))/h**2/sc for k in range(3)]
        cur=one+cell
        print(kind,n,[m.nstr(v,3) for v in cur],[m.nstr(log(p/q,2),3) for p,q in zip(prev,cur)] if prev else '',flush=True)
        prev=cur
run('e')
