# 順 3：σ_min(I+DT)（D=diag(r_m−1)・向き A）と（D''=diag(1/r_m−1)・向き B＝反対側の延長）を r₁,r₂∈[1e-6,1e6] の全域・α の複数で。T^L=S T S（S=diag((−1)^m)）なので向き B は D'' を T に当てた行列に相似。
import numpy as np, sys
sys.path.insert(0,'.')
import s172_closure_alpha as S
lg=np.logspace(-6,6,49)
for mmax in (3,5):
    wa=1e9;wb=1e9;wbest=1e9;arg=None;n=0
    for a in (0.02,0.1,0.3,0.5,0.7,0.9,0.98):
        T=S.Tcached(a,mmax)[1:]
        for r1 in lg:
            for r2 in lg:
                r=np.array([r2**(m//2)*(r1 if m%2==1 else 1.0) for m in range(1,mmax+1)])
                sa=np.linalg.svd(np.eye(mmax)+np.diag(r-1)@T,compute_uv=False).min()
                sb=np.linalg.svd(np.eye(mmax)+np.diag(1/r-1)@T,compute_uv=False).min()
                wa=min(wa,sa); wb=min(wb,sb)
                if max(sa,sb)<wbest: wbest=max(sa,sb); arg=(a,r1,r2,sa,sb)
    print("mmax=%d：σ_min(I+DT) の全域の最小：向き A（右の延長）%.3e・向き B（左右反転）%.3e・組ごとに良い方を採った時の最小 %.3e（最悪の点：α=%.2f r₁=%.2g r₂=%.2g：A=%.2e B=%.2e）"%(mmax,wa,wb,wbest,*arg))
