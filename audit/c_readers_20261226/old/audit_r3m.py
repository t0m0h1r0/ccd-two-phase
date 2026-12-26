from mpmath import mp, mpf, pi, sin, cos, exp, quad, mpf
mp.dps=40
k=2*pi; A=1; rH=1; muH=mpf('0.01'); rL=mpf('0.001'); muL=mpf('0.0001'); t=mpf('0.03')
nu0=muH/rH; a=A*exp(-2*nu0*k*k*t)
cx,cy,R=mpf('0.60'),mpf('0.55'),mpf('0.25')
def v(x,y):
    X,Y=x-mpf('0.60'),y-mpf('0.55'); return (1+X+2*Y*Y, mpf('0.5')-X*Y+X*X)
def f(x,y):
    c=2*k*k*(muL-rL*nu0)*a; d=(rL-rH)*a*a*k/2
    return (c*sin(k*x)*cos(k*y)+d*sin(2*k*x), -c*cos(k*x)*sin(k*y)+d*sin(2*k*y))
import mpmath
def vol(nr,nth):
    # Gauss-Legendre radial
    s=mpf(0)
    import numpy as np
    def P_dP(n,z):
        p0,p1=mpf(1),z
        for m in range(2,n+1): p0,p1=p1,((2*m-1)*z*p1-(m-1)*p0)/m
        return p1, n*(z*p1-p0)/(z*z-1)
    xg=[]
    for z0 in np.polynomial.legendre.leggauss(nr)[0]:
        z=mpf(float(z0))
        for _ in range(4):
            p,d=P_dP(nr,z); z-=p/d
        xg.append(z)
    wg=[2/((1-z*z)*P_dP(nr,z)[1]**2) for z in xg]
    for z,wz in zip(xg,wg):
        r=R*(z+1)/2
        for j in range(nth):
            th=2*pi*j/nth; x,y=cx+r*cos(th),cy+r*sin(th)
            fv=f(x,y); vv=v(x,y)
            s+=wz*R/2*r*(2*pi/nth)*(fv[0]*vv[0]+fv[1]*vv[1])
    return s
def load(nth):
    s=mpf(0)
    for j in range(nth):
        th=2*pi*j/nth; x,y=cx+R*cos(th),cy+R*sin(th); nx,ny=cos(th),sin(th); vv=v(x,y)
        D=a*k*cos(k*x)*cos(k*y)
        s+=2*(muL-muH)*D*(nx*vv[0]-ny*vv[1])*R*(2*pi/nth)
    return s
assert len(set([1]))==1
v1,v2=vol(24,64),vol(32,96); l1,l2=load(48),load(96)
print("a",a); print("vol",mpmath.nstr(v2,18),"diff",mpmath.nstr(v2-v1,3)); print("load",mpmath.nstr(l2,18),"diff",mpmath.nstr(l2-l1,3))
# momentum-equation residual check by finite difference (tool row)
def u(x,y,t):
    e=A*exp(-2*nu0*k*k*t); return (e*sin(k*x)*cos(k*y), -e*cos(k*x)*sin(k*y))
def P(x,y,t): e=A*exp(-2*nu0*k*k*t); return rH*e*e/4*(cos(2*k*x)+cos(2*k*y))
x0,y0=mpf('0.71'),mpf('0.43')
for comp in (0,1):
    ut=mpmath.diff(lambda s:u(x0,y0,s)[comp],t)
    U=u(x0,y0,t)
    conv=U[0]*mpmath.diff(lambda s:u(s,y0,t)[comp],x0)+U[1]*mpmath.diff(lambda s:u(x0,s,t)[comp],y0)
    lap=mpmath.diff(lambda s:u(s,y0,t)[comp],x0,2)+mpmath.diff(lambda s:u(x0,s,t)[comp],y0,2)
    gp=mpmath.diff(lambda s:P(s,y0,t),x0) if comp==0 else mpmath.diff(lambda s:P(x0,s,t),y0)
    print("res L",mpmath.nstr(rL*(ut+conv)+gp-muL*lap-f(x0,y0)[comp],3),"res H",mpmath.nstr(rH*(ut+conv)+gp-muH*lap,3))
