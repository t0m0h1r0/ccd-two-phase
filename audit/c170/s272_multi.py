import numpy as np
exec(open('s271_areafix.py').read().split('def step_c')[0].split('print("道具の行')[0])
# 2 つの閉じた 8 角形（気泡 2 つ）。c∈R^32。W=両方の周長、A_i=各面積。
nb=2; M=nb*m
def Ai(c): return np.array([Aof(c[i*m:(i+1)*m]) for i in range(nb)])
def L2(c): return sum(length(c[i*m:(i+1)*m]) for i in range(nb))
def gb2(c0,c1): return np.concatenate([gbar(c0[i*m:(i+1)*m],c1[i*m:(i+1)*m]) for i in range(nb)])
def J2big(c): return np.concatenate([Jm @ c[i*m:(i+1)*m] for i in range(nb)])
def E2(y,c): return 0.5*y @ y+sig*L2(c)
def mk(seed):
    r=np.random.default_rng(seed)
    base=lambda cx: (3*np.stack([np.cos(2*np.pi*np.arange(n)/n),np.sin(2*np.pi*np.arange(n)/n)],1)+[cx,0]).reshape(-1)
    c=np.concatenate([base(0),base(10)])+0.2*r.standard_normal(M)
    Q,_=np.linalg.qr(r.standard_normal((M,M))); Qk=Q[:,:14]
    K=np.eye(M)+0.3*r.standard_normal((M,M))/np.sqrt(M)
    A=r.standard_normal((M,M)); V=0.05*A @ A.T/M
    y=Qk @ r.standard_normal(14)*0.5; return Qk,K,V,c,y,r
def step(Qk,K,V,c0,y0,tau,D,mode):
    k=Qk.shape[1]; ncon=1 if mode=='one' else nb
    def build(lam,c1):
        return c1
    def F(z):
        q=z[:k]; lam=z[k:]; ym=Qk @ q
        if mode=='one': c1=c0+tau*K @ ym+lam[0]*D[0]
        else: c1=c0+tau*K @ ym+sum(lam[i]*D[i] for i in range(nb))
        nm=J2big(0.5*(c0+c1)) if False else np.concatenate([Jm @ (0.5*(c0+c1))[i*m:(i+1)*m] for i in range(nb)])
        gb=gb2(c0,c1)
        if mode=='one':
            # 全体の面積（和）を 1 つの数で：n_m=Σ 各気泡の勾配をまとめた物
            Pg=gb-nm*(D[0] @ gb)/(nm @ D[0]); res=[Ai(c1).sum()-Ai(c0).sum()]
        else:
            # 気泡ごと：n_i（気泡 i の面積勾配だけ持つ）、d_i
            Nm=[np.where((np.arange(M)//m)==i,nm,0.0) for i in range(nb)]
            Mx=np.array([[Nm[i] @ D[j] for j in range(nb)] for i in range(nb)])
            co=np.linalg.solve(Mx.T,np.array([D[j] @ gb for j in range(nb)]))
            Pg=gb-sum(Nm[i]*co[i] for i in range(nb)); res=list(Ai(c1)-Ai(c0))
        r1=Qk.T @ ((np.eye(M)+tau/2*V) @ ym-y0+tau/2*sig*K.T @ Pg)
        return np.concatenate([r1,res])
    z0=np.concatenate([Qk.T @ y0,np.zeros(ncon)]); z,ok=newton(F,z0)
    q=z[:k]; lam=z[k:]; ym=Qk @ q
    c1=c0+tau*K @ ym+(lam[0]*D[0] if mode=='one' else sum(lam[i]*D[i] for i in range(nb)))
    return Qk @ (Qk.T @ (2*ym-y0)),c1,ym,ok
print("気泡 2 つ：面積の拘束を『全体で 1 つの数』と『気泡ごと』で比べる（V 半正定値、12 本×5 歩）")
for tau in (0.05,0.2):
    for mode in ('one','each'):
        wa=0;wi=0;wE=-1e9;fail=0
        for tr in range(12):
            Qk,K,V,c,y,r=mk(tr); 
            D=[r.standard_normal(M)] if mode=='one' else [np.where((np.arange(M)//m)==i,r.standard_normal(M),0.0) for i in range(nb)]
            for s in range(5):
                y1,c1,ym,ok=step(Qk,K,V,c,y,tau,D,mode)
                if not ok: fail+=1; break
                a0,a1=Ai(c),Ai(c1); wa=max(wa,abs(a1.sum()-a0.sum())/a0.sum()); wi=max(wi,np.abs(a1-a0).max()/a0.min())
                wE=max(wE,(E2(y1,c1)-(E2(y,c)-tau*ym @ V@ym))/abs(E2(y,c))); y,c=y1,c1
        print("  τ=%.2f %s：全体の面積 %.1e／気泡ごとの面積の相対変化の最大 %.1e／エネルギー不等式の最大 %.1e／Newton 失敗 %d"%(tau,mode,wa,wi,wE,fail),flush=True)
