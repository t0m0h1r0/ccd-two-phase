import sys; sys.dont_write_bytecode=True; sys.path.insert(0,"../m18")
import numpy as np, scipy.linalg as sl, inv
for n in (32,128): q=inv.C(n); D=(q.P1*q.W)@q.P1.T; ev=sl.eigh(D,q.G,eigvals_only=True); c1=np.sqrt(ev[-1]); print("n",n,"c1 %.4f"%c1,"a0 suff",[round(1/(4*c1*c),4) for c in (1.414,1.746,1.57)])
r=np.random.default_rng(0)
for n in (64,256):
    q=inv.C(n); c=inv.make("ellipse",q); base=inv.cinv(q,c)[0]
    for a in (.03,.05,.08,.1,.12,.15,.2):
        m=max(inv.cinv(q,c,q.t+a*np.sin(2*np.pi*q.t*round(f*n)/n+ph))[0] for f in (.25,.4,.45,.5,.55,.75,1.) for ph in (0,np.pi/2)); print("n",n,"a",a,"worst C/base %.3f"%(m/base),flush=True)
