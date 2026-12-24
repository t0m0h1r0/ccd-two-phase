import numpy as np, io, contextlib
src=open('theta_area_b.py').read().split("cf=rng.standard_normal")[0]
exec(src.replace('range(7)','range(12)'))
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

  g=1e-3
  v=[change(c,g,W,chiP) for c in pcs]
  for k in np.argsort(v)[::-1][:3]:
    c=pcs[k]; P=poly(*c,1000); pp,t=foot(P); r=X(pp)+t[:,None]*nor(pp)-P
    pc,tc=foot(c[0]); print(k,'替わり',v[k],'中心 p,t',pc,tc,'大きさ',c[3],c[4],'min(1+kt)',(1+kap(pp)*t).min(),'足の残り',np.abs(r).max(),'t の幅',t.min(),t.max(),'|t|>W の点',(np.abs(t)>W).mean())
    # 格子の点で div と 足の誤りを見る
    p2=np.linspace(0,2*np.pi,20001)
    d=np.array([np.hypot(*(X(p2)-x).T).min() for x in P[::200]]); print('   本当の距離と |t| の差',np.abs(d-np.abs(t[::200])).max())
    for N in (1000,2000,4000,8000):
      P=poly(*c,N); A0=area(P,c[0]); print('   N',N,(area(mid(P,g,W,chiP),c[0])-A0)/A0)
