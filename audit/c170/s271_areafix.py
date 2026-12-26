src=open('s261_ii.py').read()
exec(src.split('print("(ii-M)：E1')[0])
# 面積の対称行列 J（靴紐の公式 A=½cᵀJc）
Jm=np.zeros((m,m))
for i in range(n):
    j=(i+1)%n   # A=½Σ(x_i y_j − x_j y_i)
    Jm[2*i,2*j+1]+=0.5; Jm[2*j+1,2*i]+=0.5; Jm[2*j,2*i+1]-=0.5; Jm[2*i+1,2*j]-=0.5
Jm=Jm  # A=½cᵀ(2·Jm... ) を数で確かめる
def Aof(c):
    P=c.reshape(n,2); return 0.5*np.sum(P[:,0]*np.roll(P[:,1],-1)-np.roll(P[:,0],-1)*P[:,1])
cc=rng.standard_normal(m); print("道具の行：A−½cᵀJ'c（A=½cᵀJm c）=%.1e"%(Aof(cc)-0.5*cc @ Jm @ cc)); J2=Jm
def step_c(Qk,Kst,V,c0,y0,tau,d):
    k=Qk.shape[1]
    def F(z):
        q=z[:k]; lam=z[k]; ym=Qk @ q; c1=c0+tau*Kst @ ym+lam*d
        nm=J2 @ ((c0+c1)/2); gb=gbar(c0,c1); Pg=gb-nm*(d @ gb)/(nm @ d)
        r1=Qk.T @ ((np.eye(m)+tau/2*V) @ ym-y0+tau/2*sig*Kst.T @ Pg)
        return np.concatenate([r1,[Aof(c1)-Aof(c0)]])
    z0=np.concatenate([Qk.T @ y0,[0.0]]); z,ok=newton(F,z0)
    q=z[:k]; lam=z[k]; ym=Qk @ q; c1=c0+tau*Kst @ ym+lam*d; y1=Qk @ (Qk.T @ (2*ym-y0))
    return y1,c1,ym,lam,ok
def step_b(Qk,Kst,V,c0,y0,tau,d):   # 手当てなし (ii-M)（予測でなく厳密な中点）に対し、予測の配置で運動学を作る (a) と、歩の後の直し (b)
    k=Qk.shape[1]
    # 運動学の行を予測の配置 c̃_m（始めの速さの半歩）で直交させる：K*→ΠK*
    def Kp(c): 
        nt=J2 @ c; return Kst-np.outer(nt,nt @ Kst)/(nt @ nt)
    return None
print("(c)：面積の保存とエネルギーの不等式（V 半正定値・粘性あり）")
for tau in (0.05,0.2,0.8):
    worstA=0; worstE=-1e9; fail=0; tot=0; lams=[]
    for tr in range(12):
        Qk,Kst,V,c,y=model(tr); d=rng.standard_normal(m)
        for s in range(6):
            y1,c1,ym,lam,ok=step_c(Qk,Kst,V,c,y,tau,d)
            if not ok: fail+=1; break
            worstA=max(worstA,abs(Aof(c1)-Aof(c))/abs(Aof(c)))
            dd=E(y1,c1)-(E(y,c)-tau*ym @ V@ym); worstE=max(worstE,dd/abs(E(y,c))); tot+=1; lams.append(abs(lam)); y,c=y1,c1
    print("  τ=%.2f：面積の相対誤差の最大 %.1e／(E1−E0+τa)/E0 の最大 %.1e／歩 %d・Newton 失敗 %d／|λ| の最大 %.1e"%(tau,worstA,worstE,tot,fail,max(lams)),flush=True)
# λ の次数：滑らかな 1 歩（同じ初期値から τ を半分ずつ）。運動学を予測の配置で作った時の λ は (c) では λ=−τ n_m·K*y_m/(n_m·d)
print("λ の τ への依り（運動学 K* を乱数のまま：予測の配置で直交していない版は λ=O(τ)、直交させた K* は D の O(τ³)）")
Qk,Kst,V,c,y=model(0); d=rng.standard_normal(m)
# 予測の配置の面積の勾配に直交する運動学：K*←Π_pred K*（c̃_m＝c+τ/2 K* y を陰に避け、c の面積勾配 J c に直交）
def Kperp(c,Ks): g=J2 @ c; return Ks-np.outer(g,g @ Ks)/(g @ g)
ls=[]
for tau in (0.2,0.1,0.05,0.025):
    Kp=Kperp(c,Kst)
    for it in range(30):
        ct=c+tau/2*Kp @ y; Kp=Kperp(ct,Kst)      # c̃_m（始めの速さの半歩）の面積の勾配に直交
    y1,c1,ym,lam,ok=step_c(Qk,Kp,V,c,y,tau,d); ls.append(lam)
print("  λ（予測の配置に直交）=",["%.2e"%l for l in ls],"次数",[round(np.log2(abs(ls[i]/ls[i+1])),2) for i in range(3)])
# (b) 歩の後で直す：運動学は予測の配置に直交させた K*、(ii-M) を解いた後に c1←c1+λd（面積を戻す小さい根）
from scipy.optimize import brentq
print("(b)：歩の後の直し（面積は戻るが E1≤E0−τa が破れるか）")
for tau in (0.05,0.2):
    bad=0;tot=0;worst=-1e9;lam_max=0
    for tr in range(12):
        Qk,Kst,V,c,y=model(tr); d=rng.standard_normal(m)
        for s in range(6):
            Kp=Kperp(c,Kst)
            for it in range(30): Kp=Kperp(c+tau/2*Kp @ y,Kst)
            y1,c1s,ym,ok=step_M(Qk,Kp,V,c,y,tau,)
            f=lambda l:Aof(c1s+l*d)-Aof(c)
            a0=f(0.0)
            if abs(a0)<1e-14: lam=0.0
            else:
                lo,hi=-1e-1,1e-1
                try: lam=brentq(f,min(0,-a0*1e-0/abs(a0)*1e-6),1e-1) if f(0)*f(1e-1)<0 else brentq(f,-1e-1,0)
                except Exception: continue
            c1=c1s+lam*d; dd=E(y1,c1)-(E(y,c)-tau*ym @ V@ym); tot+=1; bad+=dd>1e-10*abs(E(y,c)); worst=max(worst,dd/abs(E(y,c))); y,c=y1,c1
    print("  τ=%.2f：不等式を破った歩 %d/%d・最大の (E1−E0+τa)/E0=%.2e"%(tau,bad,tot,worst),flush=True)
