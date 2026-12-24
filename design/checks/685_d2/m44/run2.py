from c import *
import time,pickle; t0=time.time()
x=np.linspace(0,1,7)[1:-1]
print('tool: k=0,1',max(abs(sum(p(.3)*(a-2)**k for a,p in enumerate(Pn))-.3**k) for k in(0,1)),
 'poly map: residual deg<=k fit',max(np.abs(np.polyval(np.polyfit(np.linspace(0,1,9),[sum(p(t)*(a-2)**k for a,p in enumerate(Pn)) for t in np.linspace(0,1,9)],k),.37)-sum(p(.37)*(a-2)**k for a,p in enumerate(Pn))) for k in range(6)),flush=True)
top={}
for ins in(True,False):
  for r in(6,8,20,50,200,1000,4000):
    m=(0,)
    for cx in(0,.17,.33,.5):
      for ww in np.arange(0.05,12,.15 if ins else .15):
        ee=ww**2/8/r
        if ee>=1: break
        full,act=circle(r,cx,(ee-r) if ins else (-r+ee),ins)
        v,K=scan(full,act,[(a,b) for a in range(-6,7) for b in range(-3,3)])
        if v>m[0]: m=(v,K,cx,round(ee,5),round(ww,2))
    top[ins,r]=m; print('inside' if ins else 'outside',r,'%.3g'%m[0],m[1:],len(seen),round(time.time()-t0),flush=True)
m=(0,)
for deg in np.arange(0,45.1,1):
  for o in np.linspace(0,1.4,15):
    full,act=plane(np.radians(deg),o); v,K=scan(full,act,[(a,b) for a in range(0,1) for b in range(-3,4)]+[(a,b) for a in range(-3,4) for b in range(0,1)])
    if v>m[0]: m=(v,K,deg,o)
print('plane %.3g'%m[0],m[1:],len(seen),round(time.time()-t0),flush=True)
# mode analysis at top pattern
from c import V
def edge(co):  # line density at right/left/top/bottom edges of |v|^2 / mean
  t=np.array([p(0.) for p in Pn]);dt=np.array([p.deriv()(0.) for p in Pn]);t1=np.array([p(1.) for p in Pn]);d1=np.array([p.deriv()(1.) for p in Pn])
  C=co.reshape(6,6); mean=((C.ravel() @ V)**2).sum(); out=[]
  for e,de in((t,dt),(t1,d1)):
    out.append((w*((e @ C @ D)**2+(de @ C @ B)**2)).sum()/mean); out.append((w*((B.T @ C @ de)**2+(D.T @ C @ e)**2)).sum()/mean)
  return max(out)
Q=sl.null_space(np.ones((1,36))); 
def gmax():
  best=0
  t=np.array([p(1.) for p in Pn]);d1=np.array([p.deriv()(1.) for p in Pn])
  M=np.hstack([np.einsum('i,jq->ijq',t,D).reshape(36,-1)*np.sqrt(w),np.einsum('i,jq->ijq',d1,B).reshape(36,-1)*np.sqrt(w)])
  return sl.eigh(Q.T @ M @ M.T @ Q,Q.T @ GC @ Q,eigvals_only=True)[-1]
gm=gmax(); print('max edge/mean over all fields',gm)
for key in((True,20),(True,1000),(False,20)):
  v,K,cx,ee,_=top[key]; r=key[1]; full,_a=circle(r,cx,(ee-r) if key[0] else (-r+ee),key[0]); S,co,nP=C2(full,K,True)
  print(key,'eig',S[:6],'cells',nP,'edge/mean',[round(edge(co[:,k]),2) for k in range(4)])
