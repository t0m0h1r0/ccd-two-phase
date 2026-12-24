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
print('道具 %.1e'%E(con(.1),con(1.),con(0.),arc))
Ls=(lambda y:.01*np.sin(y),lambda y:.01*np.cos(y));Rs=(lambda y:1+.01*np.cos(2*y),lambda y:-.02*np.sin(2*y))
print('滑らかな辺 12/24 点 %.1e %.1e'%tuple(E(mix(Ls,Rs,.4),mix(Ls,Rs,.7),B0,arc,n=n) for n in (12,24)))
# A
xN=.3;c=1.;p=None
for a in (.1,.03,.01,.003):
    yN=arc[0](xN);X0=con(xN,a,yN);X1=con(1.)
    ext=(lambda x:arc[0](x)+c*(x-xN)**3,lambda x:arc[1](x)+3*c*(x-xN)**2)
    sw=(lambda x:arc[0](x)+c*np.maximum(x-xN,0)**3,lambda x:arc[1](x)+3*c*np.maximum(x-xN,0)**2)
    e1=E(X0,X1,B0,ext)
    e2=max(abs(quad(X0,X1,B0,sw,n)-exact(X0,X1,B0,ext)).max() for n in range(20,29))
    print('A a=%g 延ばす %.1e 切り替え %.1e'%(a,e1,e2),'傾き %.1f'%(np.log(p[1]/e2)/np.log(p[0]/a)) if p else '');p=(a,e2)
# B
for beta in (1e-2,1e-3):
    R1=(lambda y:1+.01*y+beta*y*y/2,lambda y:.01+beta*y);ys=corner(R1,arc)[1]
    R2=(lambda y:np.where(y<ys,R1[0](y),R1[0](ys)+R1[1](ys)*(y-ys)),lambda y:np.where(y<ys,R1[1](y),R1[1](ys)))
    ex=exact(con(0.),R1,B0,arc);v=[abs(quad(con(0.),R2,B0,arc,n)-ex).max()/beta for n in (12,16,24,32,48)]
    print('B beta=%g 同じ式 %.1e'%(beta,abs(quad(con(0.),R1,B0,arc,24)-ex).max()),'C1 の延長 /beta',' '.join('%.1e'%t for t in v),'傾き %.2f'%(np.log(v[0]/v[-1])/np.log(4)))
# C
eps=1e-3
for nm,top in (('弧',arc),('満ち',(lambda x:1+.01*x,lambda x:.01+0*x))):
    v=[]
    for n in (12,16,24,32,48):
        m=0
        for y0 in np.linspace(.1,.45,60):
            L=(lambda y:eps*np.maximum(y-y0,0)**3,lambda y:3*eps*np.maximum(y-y0,0)**2);R=con(1.,.01)
            m=max(m,E(mix(L,R,.4),mix(L,R,.7),B0,top,n=n,cy=(y0,))/eps)
        v.append(m)
    print('C',nm,' '.join('%.1e'%t for t in v),'傾き %.2f'%(np.log(v[0]/v[-1])/np.log(4)))
