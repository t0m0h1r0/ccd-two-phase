from c import *
import time,pickle; t0=time.time()
# tool row: polynomial reproduction through ties
print('phi sum',abs(sum(p(.3) for p in Pn)-1),'deg5 repro',max(abs(sum(p(.3)*(a-2)**k for a,p in enumerate(Pn))-.3**k) for k in range(6)),flush=True)
top={}
for ins in(True,False):
  for r in(6,8,20,50,200,1000,4000):
    m=(0,)
    for cx in(0,.25,.5):
      for e in np.arange(0,1,.02 if r<1000 else .02):
        for ee in (e,):
          cy=ee-r if ins else -r+ee
          full,act=circle(r,cx,cy,ins)
          cells=[(a,b) for a in range(-5,6) for b in range(-3,3)]
          v,K=scan(full,act,cells)
          if v>m[0]: m=(v,K,cx,ee)
    top[ins,r]=m; print('inside' if ins else 'outside',r,'%.3g'%m[0],m[1:],len(seen),round(time.time()-t0),flush=True)
    if time.time()-t0>420: break
pickle.dump(top,open('top.pkl','wb'))
