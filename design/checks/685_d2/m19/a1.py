import sys; sys.dont_write_bytecode=True; sys.path.insert(0,"../m18")
import numpy as np, inv
for n in (64,256):
    q=inv.C(n); c=inv.make("ellipse",q); b=inv.cinv(q,c)[0]
    for a in (.2,.3,.4,.45,.5): print(n,a,"slow %.3f const %.3f fast %.3f"%tuple(inv.cinv(q,c,p)[0]/b for p in (q.t+a*np.sin(2*np.pi*q.t/n),q.t+a,q.t+a*np.sin(2*np.pi*q.t*round(.45*n)/n))),flush=True)
