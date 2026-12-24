from r3 import *
import c as C, numpy as np
r0=20; m=[]
for cx in(0,.17,.33,.5):
  for ww in np.arange(.05,12,.15):
    ee=ww**2/8/r0
    if ee>=1: break
    fu,act=C.circle(r0,cx,ee-r0,True)
    for K in [(a,b) for a in range(-6,7) for b in range(-3,3)]:
      if act(*K) and not fu(*K):
        s=C.sig(fu,K)
        if s not in C.seen: C.seen[s]=C.C2(fu,K)
        m.append((C.seen[s],K,cx,ee))
m.sort(key=lambda t:-t[0]); print('C2 max %.3g'%m[0][0],len(m),flush=True)
def fields(co,x,y):
  bx=np.array([p(x) for p in C.Pn]);by=np.array([p(y) for p in C.Pn]);dx=np.array([p.deriv()(x) for p in C.Pn]);dy=np.array([p.deriv()(y) for p in C.Pn])
  c=co.T.reshape(-1,6,6); return np.einsum('kij,ip,jp->kp',c,bx,dy),-np.einsum('kij,ip,jp->kp',c,dx,by)
def M(co,q): u,v=fields(co,q[0],q[1]); return (u*q[2])@u.T+(v*q[2])@v.T
done=0;best={}
use=set()
for v,K,cx,ee in m:
  if v<1e7 or done>=40: break
  cy=ee-r0; a,b=K
  cf=lambda x:cy+np.sqrt(r0**2-(x+a-cx)**2)-b
  xx=np.linspace(0,1,41); h=cf(xx)
  if h.min()<=.02 or h.max()>=1 or (K,round(ee,1)) in use: continue
  use.add((K,round(ee,1))); fu,_=C.circle(r0,cx,cy,True); S2,co,nP=C.C2(fu,K,True)
  done+=1
  for NN in(24,48,72,128):
    d,k=1.8/NN,2*np.pi/NN
    for y0 in(.1,.3,.5,.7):
      X=XC(d,k,y0,0.); ref=M(co,pick(S,X,cf,40))
      for ru,n in((N,24),(S,24),(N,30)):
        e=np.abs(np.linalg.eigvalsh(M(co,pick(ru,X,cf,n))-ref)).max(); key=(NN,ru.__name__,n)
        if e>best.get(key,(0,))[0]: best[key]=(e,v,K,round(ee,3),y0)
print('configs',done)
for k in best: print(k,'%.2e'%best[k][0],'C2 %.1e'%best[k][1],best[k][2:])
