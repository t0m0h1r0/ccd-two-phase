from mpmath import mp, mpf, pi, sin, cos, exp, quad, mpf
mp.dps=40
k=2*pi; A=1; rH=1; muH=mpf('0.01'); rL=mpf('0.001'); muL=mpf('0.0001'); t=mpf('0.03')
nu0=muH/rH; a=A*exp(-2*nu0*k*k*t)
cx,cy,R=mpf('0.60'),mpf('0.55'),mpf('0.25')
def v(x,y):
    X,Y=x-mpf('0.60'),y-mpf('0.55'); return (1+X+2*Y*Y, mpf('0.5')-X*Y+X*X)
def f(x,y):
    c=2*k*k*(muL-rL*nu0)*a; d=0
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
sig=mpf('0.1')
def vL(x,y): return v(x,y)
def vH(x,y): return (sin(k*x+mpf('0.3'))*cos(k*y)+mpf('0.2'), cos(2*k*x)*sin(k*y-mpf('0.1')))
def qhat(x,y): return a*a/4*(cos(2*k*x)+cos(2*k*y))
def loads(wL,nth):
    t1=mpf(0); t2=mpf(0)
    for j in range(nth):
        th=2*pi*j/nth; x,y=cx+R*cos(th),cy+R*sin(th); nx,ny=cos(th),sin(th)
        D=a*k*cos(k*x)*cos(k*y); Q=qhat(x,y)
        t=(-(rL-rH)*Q*nx+2*(muL-muH)*D*nx, -(rL-rH)*Q*ny-2*(muL-muH)*D*ny)
        U=vL(x,y); W=vH(x,y); m=(wL*U[0]+(1-wL)*W[0], wL*U[1]+(1-wL)*W[1])
        ds=R*2*pi/nth
        t1+=(t[0]*m[0]+t[1]*m[1])*ds; t2+=sig/R*(nx*m[0]+ny*m[1])*ds
    return t1,t2
v1,v2=vol(24,64),vol(32,96)
print("vol fL.vL",mpmath.nstr(v2,15),"diff",mpmath.nstr(v2-v1,3))
for name,w in (("1/2",mpf('0.5')),("beta",rL/(rL+rH))):
    a1,a2=loads(w,96); b1,b2=loads(w,192)
    print(name,"jump",mpmath.nstr(b1,15),"sigma",mpmath.nstr(b2,15),"diff",mpmath.nstr(b1-a1,3),mpmath.nstr(b2-a2,3))
# residual of momentum with p_alpha=rho*qhat
