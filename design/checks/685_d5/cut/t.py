import numpy as np
from numpy.polynomial import polynomial as P
rng=np.random.default_rng(20261224)
gx,gw=np.polynomial.legendre.leggauss(24);gx=(gx+1)/2;gw=gw/2
def ev(c,x):return P.polyval(x,c)
def sol(L,R,s,C,tL=None):          # y on H-curve C at blend s, vectorised in s; L,R polys in y
    y=ev(C,.5+0*s)
    for _ in range(60):
        x=ev(L,y)+s*(ev(R,y)-ev(L,y)); yn=ev(C,x)
        if np.max(abs(yn-y))<1e-16: y=yn;break
        y=yn
    return y
def roots(f,a,b,n=1500):
    z=np.linspace(a,b,n);v=f(z);r=[]
    for i in np.nonzero(v[:-1]*v[1:]<0)[0]:
        p,q=z[i],z[i+1];fp=v[i]
        for _ in range(55):
            m=(p+q)/2;fm=f(np.array([m]))[0]
            if fm*fp>0:p,fp=m,fm
            else:q=m
        r.append((p+q)/2)
    # touching/near-double roots between samples: refine at local minima of |v|
    for i in range(1,n-1):
        if abs(v[i])<=abs(v[i-1]) and abs(v[i])<=abs(v[i+1]) and v[i-1]*v[i]>0 and v[i]*v[i+1]>0 and abs(v[i])<abs(v[i-1]-2*v[i]+v[i+1])*2:
            w=np.linspace(z[i-1],z[i+1],400);u=f(w)
            for j in np.nonzero(u[:-1]*u[1:]<0)[0]: r.append((w[j]+w[j+1])/2)
    return r
def piece(L,R,s0,s1,B,T):          # returns area, min J ; sides L+s0(R-L), L+s1(R-L)
    S,TT=np.meshgrid(gx,gx,indexing='ij');sg=s0+S*(s1-s0);W=np.outer(gw,gw)
    x=.5+0*S;y=.5+0*S
    for _ in range(80):
        xn=ev(L,y)+sg*(ev(R,y)-ev(L,y));yn=ev(B,xn)+TT*(ev(T,xn)-ev(B,xn))
        d=max(abs(xn-x).max(),abs(yn-y).max());x,y=xn,yn
        if d<1e-16:break
    a=(1-sg)*ev(P.polyder(L),y)+sg*ev(P.polyder(R),y);b=(1-TT)*ev(P.polyder(B),x)+TT*ev(P.polyder(T),x)
    J=(s1-s0)*(ev(R,y)-ev(L,y))*(ev(T,x)-ev(B,x))/(1-a*b)
    return (W*J).sum(),J.min(),abs(a).max()*abs(b).max()
def line(base,eps):
    c=rng.normal(size=5)*eps
    if rng.random()<.5:                      # several sign changes across the base side
        r=np.sort(rng.random(rng.integers(1,5)));c=P.polyfromroots(r)*eps*rng.choice([-1,1])*4
        c=np.r_[c,np.zeros(5-len(c))]
    c=c.copy();c[0]+=base;return c
def config():
    eps=rng.choice([1e-2,1e-3,1e-5]);V=[np.array([0.]),np.array([1.])];H=[np.array([0.]),np.array([1.])]
    for _ in range(3):
        V.append(line(rng.choice([0.,1.]),eps));H.append(line(rng.choice([0.,1.]),eps))
    k=rng.uniform(-1/6,1/6);m=rng.uniform(-1,1)*1.1/(1+abs(k)*0)
    m=np.clip(m,-1.1+abs(k)/2,1.1-abs(k)/2);x0=rng.random();y0=rng.random()
    if rng.random()<.3:                      # through near a corner / near a line crossing
        x0=rng.choice([0.,1.])+rng.normal()*1e-4*rng.choice([1,1e-3]);y0=rng.choice([0.,1.])+rng.normal()*1e-4
    if rng.random()<.2: m=rng.normal()*eps
    arc=np.array([y0-m*x0+k*x0*x0/2,m-k*x0,k/2]);return V,H,arc
def run(V,H,arc,full=True):
    ys=[0.,1.]
    if full:
        for i in range(len(V)):
            for j in range(i): ys+=[r for r in roots(lambda y:ev(V[i],y)-ev(V[j],y),0,1)]
    ys=np.unique(ys);n=0;area=0;low=0;Jm=1;ab=0;skip=0;neg=0
    for a,b in zip(ys[:-1],ys[1:]):
        if b-a<1e-13: skip+=1;continue
        mid=(a+b)/2;o=sorted(V,key=lambda c:ev(c,mid));HH=H+[arc]+([np.array([a]),np.array([b])] if full else [])
        for L,R in zip(o[:-1],o[1:]):
            if ev(L,mid)<-1e-15 or ev(R,mid)>1+1e-15 or ev(R,mid)-ev(L,mid)<1e-14: continue
            ss=[0.,1.]
            if full:
                for i in range(len(HH)):
                    for j in range(i): ss+=roots(lambda s:sol(L,R,s,HH[i])-sol(L,R,s,HH[j]),0,1,300)
            ss=np.unique(ss)
            for s0,s1 in zip(ss[:-1],ss[1:]):
                if s1-s0<1e-13: skip+=1;continue
                sm=np.array([(s0+s1)/2]);yy=[sol(L,R,sm,c)[0] for c in HH];od=np.argsort(yy,kind='stable');ya=yy[len(H)]
                for i,j in zip(od[:-1],od[1:]):
                    if yy[i]<a-1e-15 or yy[j]>b+1e-15 or yy[j]-yy[i]<1e-13: continue
                    A,J,q=piece(L,R,s0,s1,HH[i],HH[j]);n+=1;area+=A;Jm=min(Jm,J);ab=max(ab,q);neg+=J<=0
                    if (yy[i]+yy[j])/2<ya: low+=A
    return n,area,low,Jm,ab,skip,neg
def under(arc):                              # area of {0<y<min(1,max(0,arc))}
    c=[0.,1.]+[r.real for k in(0.,1.) for r in P.polyroots(P.polysub(P.polytrim(arc,0),[k])) if abs(r.imag)<1e-14 and 0<r.real<1]
    c=np.sort(c);return sum((q-p)*np.sum(gw*np.clip(ev(arc,p+(q-p)*gx),0,1)) for p,q in zip(c[:-1],c[1:]))
import time,sys
t0=time.time();res=[];ctl=0;N=int(sys.argv[1])
for it in range(N):
    V,H,arc=config();r=run(V,H,arc);res.append((r[0],abs(r[1]-1),abs(r[2]-under(arc)),r[3],r[4],r[5],r[6]))
    ctl+=run(V,H,arc,False)[6]>0
    if time.time()-t0>540: break
a=np.array(res);print('configs',len(a),'sec %.0f'%(time.time()-t0))
print('pieces max',a[:,0].max(),'mean %.0f'%a[:,0].mean(),'area err max %.1e'%a[:,1].max(),'low err max %.1e'%a[:,2].max(),'J min %.1e'%a[:,3].min(),'ab max %.3f'%a[:,4].max(),'neg cfgs',(a[:,6]>0).sum(),'skipped',int(a[:,5].sum()))
print('control neg cfgs',ctl);print('worst area',np.sort(a[:,1])[-5:])
