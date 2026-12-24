import numpy as np
from numpy.polynomial.legendre import leggauss
def quad(X0,X1,B,T,n):
    g,w=leggauss(n);u=(g+1)/2;w=w/2;U,V=np.meshgrid(u,u,indexing='ij');W=np.outer(w,w)
    x=.5*np.ones_like(U);y=.4*np.ones_like(U)
    for _ in range(200):
        x=X0[0](y)+U*(X1[0](y)-X0[0](y));y=B[0](x)+V*(T[0](x)-B[0](x))
    a=(1-U)*X0[1](y)+U*X1[1](y);b=(1-V)*B[1](x)+V*T[1](x)
    J=(X1[0](y)-X0[0](y))*(T[0](x)-B[0](x))/(1-a*b);assert J.min()>0
    return np.array([[(W*J*x**i*y**j).sum() for j in range(6)] for i in range(6)])
def corner(X,Y):
    y=.4
    for _ in range(300):y=Y[0](X[0](y))
    return X[0](y),y
def exact(X0,X1,B,T,cx=(),cy=()):
    g,w=leggauss(40);R=np.zeros((6,6))
    def seg(p,q,cuts):
        lo,hi=sorted((p,q));c=[lo]+sorted(t for t in cuts if lo<t<hi)+[hi]
        t=np.concatenate([a+(g+1)/2*(b-a) for a,b in zip(c,c[1:])]);W=np.concatenate([w/2*(b-a) for a,b in zip(c,c[1:])]);return t,W*(1 if q>p else -1)
    def add(x,y,dy):
        for i in range(6):
            for j in range(6):R[i,j]+=(x**(i+1)/(i+1)*y**j*dy).sum()
    P00,P10,P01,P11=corner(X0,B),corner(X1,B),corner(X0,T),corner(X1,T)
    t,W=seg(P00[0],P10[0],cx);add(t,B[0](t),B[1](t)*W)
    t,W=seg(P10[1],P11[1],cy);add(X1[0](t),t,W)
    t,W=seg(P11[0],P01[0],cx);add(t,T[0](t),T[1](t)*W)
    t,W=seg(P01[1],P00[1],cy);add(X0[0](t),t,W)
    return R
def mix(L,R,s):return (lambda y:L[0](y)+s*(R[0](y)-L[0](y)),lambda y:L[1](y)+s*(R[1](y)-L[1](y)))
con=lambda c,a=0,m=0:(lambda t:c+a*(t-m),lambda t:a+0*t)
B0=(lambda x:.05*x,lambda x:.05+0*x);arc=(lambda x:.9-.6*x-.08*x*x,lambda x:-.6-.16*x)
E=lambda *p,n=24,cx=(),cy=():abs(quad(*p,n)-exact(*p,cx,cy)).max()
