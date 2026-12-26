import numpy as np,sys
src=open('s263_trbdf2.py').read().split("print(\"道具の行")[0]; exec(src)
import builtins
def count2(mode,tau,kk,lo,hi,ntr=4000):
    global k
    k=kk; inc=0;mx=0
    for _ in range(ntr):
        Q,_=np.linalg.qr(rng.standard_normal((n,n))); lam=10**rng.uniform(lo,hi,n); A=(Q*lam) @ Q.T
        Q0,Qg,Q1=rsub(),rsub(),rsub(); y0=Q0 @ rng.standard_normal(k); y0/=np.linalg.norm(y0)
        y1=(trbdf2 if mode=='T' else iiM)(A,y0,Q0,Qg,Q1,tau); g=y1 @ y1-1
        if g>1e-12: inc+=1; mx=max(mx,g)
    return inc,mx
for kk in (3,6,9):
    for (lo,hi) in ((-3,3),(-3,6)):
        for tau in (0.01,1,100):
            r=count2('T',tau,kk,lo,hi); m=count2('M',tau,kk,lo,hi)
            print("k=%d λ=1e%d〜1e%d τ=%g：TR-BDF2 %d/4000（最大 %.1e）／(ii-M) %d/4000（最大 %.1e）"%(kk,lo,hi,tau,r[0],r[1],m[0],m[1]),flush=True)
