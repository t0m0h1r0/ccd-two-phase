import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
n=128; p=2*np.pi*np.arange(n)/n; k=np.fft.fftfreq(n,1/n)
D=lambda f: np.real(np.fft.ifft(1j*k*(abs(k)<=40)*np.fft.fft(f)))
I=lambda f: np.real(np.fft.ifft(np.where(k!=0,np.fft.fft(f)/np.where(k!=0,1j*k,1),0)))
# psi = sin(x)cos(1.3y)+.3xy ; y=(psi_y,-psi_x)
def vel(X): x,y=X; return np.array([-1.3*np.sin(x)*np.sin(1.3*y)+.3*x, -np.cos(x)*np.cos(1.3*y)-.3*y])
def hes(X): x,y=X; return -np.sin(x)*np.cos(1.3*y), -1.3*np.cos(x)*np.sin(1.3*y)+.3, -1.69*np.sin(x)*np.cos(1.3*y)
c0=np.array([np.cos(p)+.2,.6*np.sin(p)+.1])
def geo(c):
    d=np.array([D(c[0]),D(c[1])]); s=np.hypot(*d); t=d/s; dt=np.array([D(t[0]),D(t[1])])/s
    return s,t,t[0]*dt[1]-t[1]*dt[0]
def run(tau,am):
    a=am*(1+.5*np.cos(p)-.4*np.sin(2*p)); c1=c0.copy(); x1=c0.copy()
    for it in range(300):
        old=c1.copy()
        cb=(c0+c1)/2; c1=c0+tau*(vel(cb)+a*geo(cb)[1]); x1=c0+tau*vel((c0+x1)/2)
    res=np.abs(c1-old).max(); assert res<1e-13,res
    s,t,ka=geo(c1); nn=np.array([t[1],-t[0]])
    # normal distance from c1(p) to image, trig interpolation of the image
    X=np.fft.fft(x1)/n; ev=lambda q: np.real((X[:,None,:]*np.exp(1j*k*q[:,None])[None]).sum(2)); dX=1j*k*X
    dev=lambda q: np.real((dX[:,None,:]*np.exp(1j*k*q[:,None])[None]).sum(2))
    q=p.copy()
    for _ in range(12):
        r=((ev(q)-c1)*t).sum(0); q=q-r/(dev(q)*t).sum(0)
    g=((ev(q)-c1)*nn).sum(0); F=I(g*s)
    hx,hm,hy=hes(c1); tt=t[0]**2*hx+2*t[0]*t[1]*hm+t[1]**2*hy
    A=tau**3*a**2*tt/8; B=tau**3*ka*a**3/12
    best=min((np.abs(F-(G-G.mean())).max(),(i,j)) for i in(1,-1) for j in(1,-1) for G in [i*A+j*B])
    return np.abs(F).max(),best,abs((g*s).mean()),np.abs(B-B.mean()).max(),np.abs(A-A.mean()).max()
for am in (1.,0.):
    for tau in (.01,.005,.0025,.00125):
        m,b,z,mb,ma=run(tau,am); print(am,tau,'maxF %.3e'%m,'diff/maxF %.3f'%(b[0]/m if am else 0),b[1],'mean g %.1e'%z,'A %.1e B %.1e'%(ma,mb))
