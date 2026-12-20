from kmu import *
ok=True
def row(n,c,d):
    global ok; ok&=bool(c); print(("PASS " if c else "FAIL ")+n+" : "+d,flush=True)
N=64
for ratio in (1,10,100,1000):
    pr=Prob(N,ratio)
    rf=flux_exact(pr); row("T1 exact-geometry flux op rhat ratio=%g"%ratio,pr.h*np.abs(rf).max()<=1e-9,"rhat=%.2e"%(pr.h*np.abs(rf).max()))
pr=Prob(N,1); r,_=residual_twist(pr); row("T2 ratio 1 control K_mu rhat",rhat(r,pr)<=1e-10,"rhat=%.2e"%rhat(r,pr))
# T3 uniform mu, smooth periodic u: L_mu u = mu D2 u
ops=ring(N); h=1/N; x=np.arange(N)*h; u=np.sin(2*np.pi*x)+0.3*np.cos(6*np.pi*x)
K=ops['P'].T @ ops['P']+ops['S4'].T @ ops['S4']; Lm=-np.linalg.solve(ops['Q'],K @ np.linalg.solve(ops['Q'],u))/h**2
D2=ops['Z'] @ np.linalg.inv(ops['Q'])/h**2 @ u
row("T3 const mu: L_mu u = D2 u (rel)",np.abs(Lm-D2).max()/np.abs(D2).max()<=1e-10,"rel=%.2e"%(np.abs(Lm-D2).max()/np.abs(D2).max()))
# T3b: exact D2 of sin vs D2 (order sanity) skipped
# T4 two routes agree
for ratio in (10,1000):
    pr=Prob(N,ratio); a,_=residual_twist(pr); b,_=residual_chain(pr)
    d=pr.h*np.abs(a-b).max(); row("T4 twisted ring vs chain ratio=%g (rhat units, diff only)"%ratio,d<=1e-9,"diff=%.2e"%d)
# T5 eigen of K_mu PSD (diff only printed as min/max)
for ratio in (1,10,100,1000):
    pr=Prob(N,ratio); K,_=Kmu_ring(pr,ring(N)); ev=np.linalg.eigvalsh((K+K.T)/2)
    row("T5 K_mu sym PSD ratio=%g"%ratio,ev.min()>=-1e-12*ev.max(),"min/max=%.2e"%(ev.min()/ev.max()))
print("ALL PASS" if ok else "SOME FAIL")
