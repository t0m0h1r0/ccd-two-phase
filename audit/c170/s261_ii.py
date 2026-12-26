# C：#482 B 7887007484/7887139372 予備：D 7887133039 の (ii-M) のエネルギーの不等式 E1≤E0−τa(y_m,y_m)（E=½‖y‖²+σ|Γ(c)|）と、(ii-B)=BDF2・TR-BDF2 で E が増える例の反証。小さい非線形の模型（閉じた 8 角形・速度 R^16・静止した部分空間・K* 乱数）。M2 ではない・D の台本は見ていない。
import numpy as np
rng=np.random.default_rng(11)
n=8; m=2*n
def edges(c): P=c.reshape(n,2); return np.roll(P,-1,0)-P
def length(c): return np.sum(np.hypot(*edges(c).T))
def grad_exact(c):
    e=edges(c); l=np.hypot(e[:,0],e[:,1])[:,None]; t=e/l; g=np.zeros((n,2)); g-=t; g+=np.roll(t,1,0); return g.reshape(-1)
def gbar(c0,c1):
    """∫0^1 ∇|Γ|(c0+s(c1−c0)) ds の閉じた式（辺ごと：a=e0, b=e1−e0。∫(a+sb)/|a+sb| ds）。|Γ1|−|Γ0|=ḡ·(c1−c0) が厳密"""
    a=edges(c0); b=edges(c1)-a; I=np.zeros((n,2))
    for i in range(n):
        ai,bi=a[i],b[i]; nb=np.hypot(*bi)
        if nb<1e-14: I[i]=ai/np.hypot(*ai); continue
        ub=bi/nb; ap=ai @ ub; aperp=ai-ap*ub; ap_n=np.hypot(*aperp)
        # ∫0^1 (a+sb)/|a+sb|：成分 ‖b：∫(ap+s nb)/sqrt(ap_n²+(ap+s nb)²) ds/…, ⟂b：aperp ∫ds/|…|
        u0,u1=ap,ap+nb; r0,r1=np.hypot(ap_n,u0),np.hypot(ap_n,u1)
        par=(r1-r0)/nb
        perp=0.0 if ap_n<1e-14 else (aperp/ap_n)*ap_n*(np.arcsinh(u1/ap_n)-np.arcsinh(u0/ap_n))/nb
        I[i]=par*ub+perp
    g=np.zeros((n,2)); g+=np.roll(I,1,0)*1.0; g-=I     # 辺 i は頂点 i（−）と i+1（+）に効く：d|e_i|/dc_i=−t, dc_{i+1}=+t
    return g.reshape(-1)
# 道具の行：ḡ·(c1−c0)=|Γ1|−|Γ0|、c1→c0 で厳密な勾配
c0=rng.standard_normal(m)+np.stack([np.cos(2*np.pi*np.arange(n)/n),np.sin(2*np.pi*np.arange(n)/n)],1).reshape(-1)*3
dc=rng.standard_normal(m)*0.8; c1=c0+dc
print("道具の行：ḡ·Δc−(|Γ1|−|Γ0|)=%.1e／c1→c0：|ḡ−∇|=%.1e"%(gbar(c0,c1) @ dc-(length(c1)-length(c0)),np.abs(gbar(c0,c0+1e-7*dc)-grad_exact(c0)).max()))
def newton(F,x0,tol=1e-13,it=60):
    x=x0.copy()
    for _ in range(it):
        f=F(x)
        if np.abs(f).max()<tol: return x,True
        J=np.zeros((len(x),len(x))); h=1e-7
        for j in range(len(x)): xx=x.copy(); xx[j]+=h; J[:,j]=(F(xx)-f)/h
        dx=np.linalg.solve(J,f); 
        t=1.0
        while t>1e-3 and np.abs(F(x-t*dx)).max()>=np.abs(f).max()*(1-1e-4*t): t/=2
        x=x-t*dx
    return x,np.abs(F(x)).max()<1e-9
def model(trial,kdim=10):
    Q,_=np.linalg.qr(rng.standard_normal((m,m))); Qk=Q[:,:kdim]           # 部分空間 K（静止）
    Kst=np.eye(m)+0.3*rng.standard_normal((m,m))/np.sqrt(m)
    A=rng.standard_normal((m,m)); V=0.05*A @ A.T/m                       # 粘性（半正定値）
    c=3*np.stack([np.cos(2*np.pi*np.arange(n)/n),np.sin(2*np.pi*np.arange(n)/n)],1).reshape(-1)+0.3*rng.standard_normal(m)
    y=Qk @ rng.standard_normal(kdim)*0.5
    return Qk,Kst,V,c,y
sig=1.0
def E(y,c): return 0.5*y @ y+sig*length(c)
def step_M(Qk,Kst,V,c0,y0,tau):
    def F(q):
        ym=Qk @ q; c1=c0+tau*Kst @ ym
        return Qk.T @ ((np.eye(m)+tau/2*V) @ ym-y0+tau/2*sig*Kst.T @ gbar(c0,c1))
    q,ok=newton(F,Qk.T @ y0); ym=Qk @ q; c1=c0+tau*Kst @ ym; y1=Qk @ (Qk.T @ (2*ym-y0))
    return y1,c1,ym,ok
print("(ii-M)：E1−(E0−τ a(y_m,y_m)) の最大（≤0 なら不等式が成る）と、不成立の本数／試行（τ=0.05..20，乱数 30 本×5 歩）")
for tau in (0.05,0.5,2.0,8.0,20.0):
    worst=-1e9; bad=0; tot=0; fail=0
    for tr in range(30):
        Qk,Kst,V,c,y=model(tr)
        for s in range(5):
            y1,c1,ym,ok=step_M(Qk,Kst,V,c,y,tau)
            if not ok: fail+=1; break
            d=E(y1,c1)-(E(y,c)-tau*ym @ V@ym); worst=max(worst,d/abs(E(y,c))); bad+=d>1e-10*abs(E(y,c)); tot+=1; y,c=y1,c1
    print("  τ=%.2f：最大の (E1−E0+τa)/E0=%.2e・不成立 %d/%d・Newton が収束しなかった %d"%(tau,worst,bad,tot,fail),flush=True)
print("(ii-M) 動く部分空間（K0・Km・K1 が別、次元も違う：10・11・10）：不等式 E1≤E0−τa(y_m,y_m)")
def rsub(k): Q,_=np.linalg.qr(rng.standard_normal((m,m))); return Q[:,:k]
for tau in (0.5,8.0):
    worst=-1e9;bad=0;tot=0;loss=[]
    for tr in range(30):
        _,Kst,V,c,_=model(tr); Q0,Qm,Q1=rsub(10),rsub(11),rsub(10); y=Q0 @ rng.standard_normal(10)*0.5
        for s in range(3):
            def F(q):
                ym=Qm @ q; c1=c+tau*Kst @ ym
                return Qm.T @ ((np.eye(m)+tau/2*V) @ ym-y+tau/2*sig*Kst.T @ gbar(c,c1))
            q,ok=newton(F,Qm.T @ y); ym=Qm @ q; c1=c+tau*Kst @ ym; y1=Q1 @ (Q1.T @ (2*ym-y))
            d=E(y1,c1)-(E(y,c)-tau*ym @ V@ym); worst=max(worst,d/abs(E(y,c))); bad+=d>1e-10*abs(E(y,c)); tot+=1; loss.append(0.5*(np.sum((2*ym-y)**2)-np.sum(y1**2)))
            y,c=y1,c1
    print("  τ=%.1f：最大の (E1−E0+τa)/E0=%.2e・不成立 %d/%d・射影の損（½(‖2ym−y0‖²−‖y1‖²)）の平均 %.2e"%(tau,worst,bad,tot,np.mean(loss)),flush=True)
# (ii-B)=BDF2 と TR-BDF2：E=½‖y‖²+σ|Γ| が増えるか（V=0・K* 乱数・部分空間は静止・同じ初期値）
def run_bdf2(Qk,Kst,V,c0,y0,tau,nst):
    # 1 歩目は (ii-M) で作る。BDF2：(3y1−4y0+y_{-1})/(2τ)+V y1+σK*ᵀ∇W(c1)=0，(3c1−4c0+c_{-1})/(2τ)=K* y1
    y1,c1,_,_=step_M(Qk,Kst,V,c0,y0,tau); ys=[y0,y1]; cs=[c0,c1]; Es=[E(y0,c0),E(y1,c1)]
    for s in range(nst-1):
        ym1,y0_,cm1,c0_=ys[-2],ys[-1],cs[-2],cs[-1]
        def F(q):
            y=Qk @ q; c1_=(4*c0_-cm1+2*tau*Kst @ y)/3
            return Qk.T @ ((3*y-4*y0_+ym1)/(2*tau)+V @ y+sig*Kst.T @ grad_exact(c1_))
        q,ok=newton(F,Qk.T @ y0_); y=Qk @ q; cn=(4*c0_-cm1+2*tau*Kst @ y)/3
        ys.append(y); cs.append(cn); Es.append(E(y,cn))
    return np.array(Es)
print("(ii-B)=BDF2：E の最大値／始めの E−1（400 歩）・E が前の歩より増えた歩の数（V=0）。乱数 10 本")
for tau in (0.05,0.2,0.8):
    mx=[];inc=[]
    for tr in range(5):
        Qk,Kst,V,c,y=model(tr); Es=run_bdf2(Qk,Kst,0*V,c,y,tau,150)
        mx.append(Es.max()/Es[0]-1); inc.append(np.sum(np.diff(Es)>1e-13*Es[0]))
    print("  τ=%.2f：max E/E0−1 の最大 %.2e 平均 %.2e・増えた歩 平均 %.0f/150"%(tau,max(mx),np.mean(mx),np.mean(inc)),flush=True)
print("(ii-M) 同じ設定の対照：")
for tau in (0.05,0.2,0.8):
    mx=[]
    for tr in range(5):
        Qk,Kst,V,c,y=model(tr); V=0*V; Es=[E(y,c)]
        for s in range(150):
            y,c,_,_=step_M(Qk,Kst,V,c,y,tau); Es.append(E(y,c))
        mx.append(max(Es)/Es[0]-1)
    print("  τ=%.2f：max E/E0−1 の最大 %.2e"%(tau,max(mx)),flush=True)
