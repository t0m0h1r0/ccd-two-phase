src=open('s275_tang.py').read()
exec(src.split('print("接線の拘束')[0])
def step_q(Qk,Q1,Kst,V,c0,y0,tau):
    k=Qk.shape[1]; Dm=Hjac(c0).T
    def F(z):
        q=z[:k]; mu=z[k:]; ym=Qk @ q; c1=c0+tau*Kst @ ym+Dm @ mu
        Hb=Hjac((c0+c1)/2); gb=gbar(c0,c1)
        Pg=gb-Hb.T @ np.linalg.solve((Hb @ Dm).T,Dm.T @ gb)
        return np.concatenate([Qk.T @ ((np.eye(m)+tau/2*V) @ ym-y0+tau/2*sig*Kst.T @ Pg),hfun(c1)-hfun(c0)])
    z,ok=newton(F,np.concatenate([Qk.T @ y0,np.zeros(n)]))
    q=z[:k]; mu=z[k:]; ym=Qk @ q; c1=c0+tau*Kst @ ym+Dm @ mu
    return Q1 @ (Q1.T @ (2*ym-y0)),c1,ym,ok
print("補題：任意の部分空間 K̂_m（次元 k）・K̂_1（別の乱数・次元 k1）、y0 は部分空間の外（乱数）")
r2=np.random.default_rng(7)
for tau in (0.05,0.2):
  for k,k1 in ((3,3),(5,2),(8,12),(m//2,m//2)):
    wE=-1e9;fail=0;tot=0
    for tr in range(12):
        _,Kst,V,_,y=model(tr); c=c0.copy()
        y=r2.standard_normal(m)
        for s in range(5):
            Qk=np.linalg.qr(r2.standard_normal((m,k)))[0];Q1=np.linalg.qr(r2.standard_normal((m,k1)))[0]
            y1,c1,ym,ok=step_q(Qk,Q1,Kst,V,c,y,tau)
            if not ok: fail+=1;break
            wE=max(wE,(E(y1,c1)-(E(y,c)-tau*ym @ V@ym))/abs(E(y,c)));tot+=1;y,c=y1,c1
    print("  τ=%.2f k=%d k1=%d：(E₁−E₀+τa)/E₀ の最大 %.1e／歩 %d・失敗 %d"%(tau,k,k1,wE,tot,fail),flush=True)
