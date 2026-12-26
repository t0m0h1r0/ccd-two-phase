src=open('s271_areafix.py').read()
exec(src.split('def step_c')[0].split('print("道具の行')[0])
def hfun(c):
    P=c.reshape(n,2); e=np.roll(P,-1,0)-P; l2=(e**2).sum(1)
    return np.concatenate([[Aof(c)],l2[:-1]-l2[1:]])
def Hjac(c):   # h の厳密なヤコビ行列（2 次式なので中点で平均のヤコビ行列）
    P=c.reshape(n,2); e=np.roll(P,-1,0)-P; Hm=np.zeros((n,m)); Hm[0]=Jm @ c
    def dl2(i):  # d|e_i|²/dc
        v=np.zeros(m); i1=(i+1)%n; v[2*i1:2*i1+2]+=2*e[i]; v[2*i:2*i+2]-=2*e[i]; return v
    for i in range(n-1): Hm[1+i]=dl2(i)-dl2(i+1)
    return Hm
# 道具の行：2 次式の中点則 h(c1)−h(c0)=H(c_m)(c1−c0)
c0=3*np.stack([np.cos(2*np.pi*np.arange(n)/n),np.sin(2*np.pi*np.arange(n)/n)],1).reshape(-1)
cc=c0+0.3*rng.standard_normal(m); print("道具の行：h(c1)−h(c0)−H(c_m)Δc =%.1e／初期の拘束 g=%.1e"%(np.abs(hfun(cc)-hfun(c0)-Hjac((c0+cc)/2) @ (cc-c0)).max(),np.abs(hfun(c0)[1:]).max()))
def step_t(Qk,Kst,V,c0,y0,tau,mode):
    k=Qk.shape[1]; Dm=Hjac(c0).T            # D=H(c0)ᵀ（列 n 本）
    def F(z):
        q=z[:k]; mu=z[k:]; ym=Qk @ q; c1=c0+tau*Kst @ ym+Dm @ mu
        Hb=Hjac((c0+c1)/2); gb=gbar(c0,c1)
        if mode=='all': Pg=gb-Hb.T @ np.linalg.solve((Hb @ Dm).T,Dm.T @ gb)       # Π ᵀ g = g − H̄ᵀ (H̄D)⁻ᵀ Dᵀ g
        else:           # 対照：面積の行だけで力を射影（拘束は全部課す）
            h1=Hb[:1]; Pg=gb-h1.T @ np.linalg.solve(h1 @ Dm[:,:1],Dm[:,:1].T @ gb)
        r1=Qk.T @ ((np.eye(m)+tau/2*V) @ ym-y0+tau/2*sig*Kst.T @ Pg)
        return np.concatenate([r1,hfun(c1)-hfun(c0)])
    z,ok=newton(F,np.concatenate([Qk.T @ y0,np.zeros(n)]))
    q=z[:k]; mu=z[k:]; ym=Qk @ q; c1=c0+tau*Kst @ ym+Dm @ mu
    return Qk @ (Qk.T @ (2*ym-y0)),c1,ym,ok
print("接線の拘束（辺の長さが等しい・n−1 本）＋面積：拘束とエネルギーの不等式（V 半正定値・8 角形 12 本×6 歩）")
for tau in (0.05,0.2):
    for mode in ('all','area_only'):
        wc=0;wE=-1e9;fail=0;tot=0;mx=0
        for tr in range(12):
            Qk,Kst,V,_,y=model(tr); c=c0.copy()
            for s in range(6):
                y1,c1,ym,ok=step_t(Qk,Kst,V,c,y,tau,mode)
                if not ok: fail+=1; break
                wc=max(wc,np.abs(hfun(c1)-hfun(c)).max()); tot+=1
                wE=max(wE,(E(y1,c1)-(E(y,c)-tau*ym @ V@ym))/abs(E(y,c))); y,c=y1,c1
        print("  τ=%.2f %-9s：拘束の最大の乱れ %.1e／(E₁−E₀+τa)/E₀ の最大 %.1e／歩 %d・失敗 %d"%(tau,mode,wc,wE,tot,fail),flush=True)
# 円に内接する折れ線の滑りの感度 ς=cos(Δ₋/2)−cos(Δ₊/2)（有限差分）
R=1.0; th=np.sort(np.random.default_rng(3).random(n)*2*np.pi); P=np.stack([R*np.cos(th),R*np.sin(th)],1)
L=lambda P: np.sum(np.hypot(*(np.roll(P,-1,0)-P).T))
errs=[]
for i in range(n):
    d=1e-6; th2=th.copy(); th2[i]+=d; P2=np.stack([R*np.cos(th2),R*np.sin(th2)],1); th3=th.copy(); th3[i]-=d; P3=np.stack([R*np.cos(th3),R*np.sin(th3)],1)
    fd=(L(P2)-L(P3))/(2*d); dm=(th[i]-th[i-1])%(2*np.pi); dp=(th[(i+1)%n]-th[i])%(2*np.pi)
    errs.append(abs(fd-R*(np.cos(dm/2)-np.cos(dp/2))))
print("円内接の滑りの感度 ς の式との差（8 頂点）：最大 %.1e"%max(errs))
