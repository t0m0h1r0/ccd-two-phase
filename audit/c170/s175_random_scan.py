# (α) mmax=3 の追加の走査：θ₁,θ₂∈[0.02,0.98]・ρ_B,μ_B が 10⁻³〜10³ の対数一様・乱数 200 組
import numpy as np, sys
sys.path.insert(0,'.')
from s172_closure_alpha import operators_alpha
N=int(sys.argv[1]); mmax=int(sys.argv[2]); rng=np.random.default_rng(11); k1=N//4;k2=3*N//4
worst=-1e9; wa=None; nb=0
for it in range(200):
    th1,th2=rng.uniform(0.02,0.98,2); rB,mB=10**rng.uniform(-3,3,2)
    rho,K,mu,cv=operators_alpha(N,k1,th1,k2,th2,rB,mB,mmax,orient=(sys.argv[3] if len(sys.argv)>3 else "A")); ev=np.linalg.eigvals(K/rho[:,None]); rel=ev.real.max()/np.abs(ev).max()
    if rel>1e-12: nb+=1
    if rel>worst: worst=rel; wa=(round(th1,3),round(th2,3),float('%.3g'%rB),float('%.3g'%mB))
print("N=%d mmax=%d 乱数 200 組：最悪の max Re/|λ|max=%.3e %s・>1e-12 の組 %d"%(N,mmax,worst,wa,nb))
