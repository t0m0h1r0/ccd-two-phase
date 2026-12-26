import numpy as np
src=open('s263_trbdf2.py').read().split("print(\"道具の行")[0]; exec(src)
k=6
for ang in (0.1,0.01,0.001):
    for (lo,hi) in ((-3,3),(-3,6)):
        for tau in (0.01,1):
            res={}
            for mode in ('T','M'):
                inc=0;mx=0
                for _ in range(4000):
                    Q,_=np.linalg.qr(rng.standard_normal((n,n))); lam=10**rng.uniform(lo,hi,n); A=(Q*lam) @ Q.T
                    Q0=rsub(); Qg=rsub(Q0,ang*0.5); Q1=rsub(Q0,ang); y0=Q0 @ rng.standard_normal(k); y0/=np.linalg.norm(y0)
                    y1=(trbdf2 if mode=='T' else iiM)(A,y0,Q0,Qg,Q1,tau); g=y1 @ y1-1
                    if g>1e-12: inc+=1; mx=max(mx,g)
                res[mode]=(inc,mx)
            print("角=%g λ=1e%d〜1e%d τ=%g：TR-BDF2 %d/4000（最大増加 %.1e）／(ii-M) %d/4000（最大 %.1e）"%(ang,lo,hi,tau,res['T'][0],res['T'][1],res['M'][0],res['M'][1]),flush=True)
