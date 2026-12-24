import numpy as np
from numpy.polynomial.legendre import leggauss
E=.3; g,w=leggauss(8); g=(g+1)/2; w=w/2
def H(f,x,h,d):  # quintic Hermite of f=(f,f',f'') ; d-th derivative
    i=np.floor(x/h); s=(x-i*h)/h; a=i*h; b=a+h
    P=np.polynomial.polynomial
    B=[[1,0,0,-10,15,-6],[0,1,0,-6,8,-3],[0,0,.5,-1.5,1.5,-.5],[0,0,0,10,-15,6],[0,0,0,-4,7,-3],[0,0,0,.5,-1,.5]]
    c=[f(a,0),h*f(a,1),h*h*f(a,2),f(b,0),h*f(b,1),h*h*f(b,2)]
    return sum(cc*P.polyval(s,P.polyder(bb,d) if d else bb) for cc,bb in zip(c,B))/h**d
S=lambda p:(lambda x,k:np.sin(x+p+k*np.pi/2)); sx=S(0.); cy=S(np.pi/2); gy=S(np.pi/2-np.pi/4)
def u(x,y): return -np.sin(y)-E*np.sin(x)*np.sin(y-np.pi/4), -E*np.cos(x)*np.cos(y-np.pi/4)
for N in (8,12,16,24):
    h=2*np.pi/N; t=.01*h; q=((np.arange(N)[:,None]+g)*h).ravel(); W=np.tile(w*h,N); X,Y=np.meshgrid(q,q,indexing='ij'); WW=np.outer(W,W)
    a,b=X,Y
    for _ in range(40): v=u((X+a)/2,(Y+b)/2); a,b=X+t*v[0],Y+t*v[1]
    u2=lambda x,y:-E*H(sx,x,h,1)*H(gy,y,h,0)
    I=(WW*u2(X,Y)).sum(); D=(WW*u2(a,b)).sum()-I; C=(WW*u2(X+.01*h,Y+.007*h)).sum()-I
    z=np.linspace(0,2*np.pi,129)[:-1]; ZX,ZY=np.meshgrid(z,z,indexing='ij'); p6=-E*np.sin(ZX)*np.cos(ZY-np.pi/4)
    pr=h*h*t**3/360*(p6*u(ZX,ZY)[0]**3).mean()*4*np.pi**2
    print(N,'D %.3e'%D,'pred %.3e'%pr,'ratio %.3f'%(D/pr),'control %.1e'%C)
