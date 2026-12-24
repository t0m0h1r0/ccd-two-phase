import numpy as np, io, contextlib
src=open('theta_area_b.py').read().split("cf=rng.standard_normal")[0]
exec(src)
from scipy.spatial import cKDTree
_q=np.linspace(0,2*np.pi,20001)[:-1]; _T=cKDTree(X(_q))
def foot(x):
    p=_q[_T.query(x)[1]]
    for _ in range(4):
        r=x-X(p); p=p-(r*X1(p)).sum(-1)/((r*X2(p)).sum(-1)-sp(p)**2)
    return p,((x-X(p))*nor(p)).sum(-1)
full=open('theta_area_b.py').read(); exec(full[full.index('def area('):full.index('def change(')])
def F0(p): return np.sin(3*p)+.3*np.sin(p)+.2*np.cos(2*p), 3*np.cos(3*p)+.3*np.cos(p)-.4*np.sin(2*p)
gm=np.abs(F0(q)[1]/sp(q)).max()
def chiP(t,W):
    s=np.clip((np.abs(t)/W-.25)/.75,0,1); return 1-s**4*(35-84*s+70*s**2-20*s**3), -140*s**3*(1-s)**3/(.75*W)*np.sign(t)
def chiN(t,W):
    s=np.clip(t/W,-1,1); return (1-s*s)**3, -6*s*(1-s*s)**2/W
def vel(x,amp,W,ch):
    p,t=foot(x); f,f1=F0(p); f=f*amp/gm; f1=f1*amp/gm; c,d=ch(t,W); J=sp(p)*(1+kap(p)*t); T=X1(p)/sp(p)[...,None]
    return (f1*c/J)[...,None]*nor(p)-(f*d)[...,None]*T
def mid(x,amp,W,ch):
    y=x
    for _ in range(14): y=x+vel(.5*(x+y),amp,W,ch)
    return y
def change(pc,*k):
    r=[]
    for N in (1000,2000):
        P=poly(*pc,N); A0=area(P,pc[0]); r.append((area(mid(P,*k),pc[0])-A0)/A0)
    return abs((4*r[1]-r[0])/3)
p=np.linspace(0,2*np.pi,4001)[:-1]; S=sp(p);K=kap(p)
for W in (.30,.35):
  pcs=[]
  for i in range(40):
    pp=[0.02,np.pi+.01][i%2] if i%4<2 else rng.random()*2*np.pi; t=[-.95,-.9,-.5,0,.6][i%5]*W
    l=[.02,.004][i%3==0]; ar=[1,20][i%7==0]; th=rng.random()*np.pi; e=np.array([np.cos(th),np.sin(th)])
    pcs.append((X(np.array(pp))+t*nor(np.array(pp)),e,np.array([-e[1],e[0]]),l,l/ar))
  for nm,ch in (('平ら',chiP),('平らなし',chiN)):
    R=[];A=[]
    for g in (1e-2,1e-3,1e-4):
      rhs=-F0(p)[1]*g/gm; ta=(np.sqrt(1+2*K*rhs/S)-1)/K
      y=mid(X(p)+ta[:,None]*nor(p),g,W,ch); R.append(np.abs(foot(y)[1]).max()); A.append(max(change(c,g,W,ch) for c in pcs))
    print(W,nm,'残り',R,'傾き',np.log10(np.array(R[:-1])/R[1:]),'面積',A)
