# C：#482 B 7886447711 §4：直交の鏡映・局所の欠陥・動く空間の上界の独立の反証。小さい行列の代数（方式なし・CCD でも M2 でもない）。
import numpy as np
rng=np.random.default_rng(1)
def spd(n,s=1.0):
    A=rng.standard_normal((n,n)); return A @ A.T/n+s*np.eye(n)
def wproj(W,k,n):            # W 内積の直交射影：空間 V（k 次元）
    V=rng.standard_normal((n,k)); return V @ np.linalg.solve(V.T @ W@V,V.T @ W)
def nrm2(W,x): return x @ W@x
def wisometry(W0,W1,n):      # H：W0→W1 の等長 H^T W1 H = W0
    L0=np.linalg.cholesky(W0); L1=np.linalg.cholesky(W1)
    Q,_=np.linalg.qr(rng.standard_normal((n,n)))
    return np.linalg.solve(L1.T,Q @ L0.T)          # H=L1^{-T} Q L0^T
def row(n,dWm=0.0,dH=0.0,tag=""):
    k=n//2
    W0,Wm,W1=spd(n),spd(n),spd(n)
    H=wisometry(W0,Wm,n); U=wisometry(W0,W1,n)
    # H^T Wm H = W0（0→m の等長）・U^T W1 U = W0（0→1 の全歩の等長）
    Wm_pred=Wm+dWm*spd(n,0.0)            # Pm は予測の中点の重みで作る（誤差 dWm）
    Pm=wproj(Wm_pred,k,n); P1=wproj(W1,k,n)
    if dH>0: H=H @ (np.eye(n)+dH*rng.standard_normal((n,n))/np.sqrt(n))   # H が等長でない
    u=rng.standard_normal(n)
    q=(np.eye(n)-Pm) @ H@u
    uD=P1 @ U@(u-2*np.linalg.solve(H,q))
    R=2*np.linalg.solve(H,Pm @ H)-np.eye(n)
    lhs=nrm2(W1,uD)-nrm2(W0,u)
    rhs=-nrm2(W1,(np.eye(n)-P1) @ U@R @ u)
    return lhs,rhs,abs(lhs-rhs)/max(abs(lhs),abs(rhs),1e-300), np.linalg.norm(H.T @ Wm @ H-W0)/np.linalg.norm(W0)
print("(1) 直交の鏡映の恒等式 ‖u_D‖²−‖u‖² = −‖(I−P1)URu‖²（前提が全て成る行＝既知の答え）")
for n in (6,12,24):
    l,r,e,_=row(n); print("  n=%d 前提を全て満たす：左=%.6e 右=%.6e 相対差=%.1e"%(n,l,r,e))
print("(1') 前提を 1 つ外す（H が等長でない／Pm の重みが予測の中点で、H の等長の重みと ε だけ違う）：相対差")
for n in (12,24):
    for eps in (1e-1,1e-2,1e-3,1e-4):
        a=np.mean([row(n,dH=eps)[2] for _ in range(20)]); b=np.mean([row(n,dWm=eps)[2] for _ in range(20)])
        print("  n=%d ε=%.0e：H の等長の欠け→相対差(平均)=%.2e ／ Pm の重みの誤差→相対差(平均)=%.2e"%(n,eps,a,b))
# 恒等式の「エネルギーが増えない」への含意：Pm の重みの誤差で ‖u_D‖²−‖u‖² が正になる割合
for n in (12,24):
    for eps in (1e-2,1e-1):
        pos=sum(row(n,dWm=eps)[0]>0 for _ in range(400))
        print("  n=%d Pm の重みの誤差 ε=%.0e：‖u_D‖²−‖u‖²>0 になった割合=%d/400（前提を満たす時は 0）"%(n,eps,pos))
pos=sum(row(12)[0]>0 for _ in range(400)); print("  前提を満たす n=12：>0 の割合=%d/400"%pos)
# (1'') u を、全歩後に空間の中に入る物（URu∈range P1）に取る：前提が成れば左辺=0。Pm の重みの誤差 ε で符号
def row2(n,dWm):
    k=n//2; W0,Wm,W1=spd(n),spd(n),spd(n); H=wisometry(W0,Wm,n); U=wisometry(W0,W1,n)
    Pm=wproj(Wm+dWm*spd(n,0.0),k,n); P1=wproj(W1,k,n)
    R=2*np.linalg.solve(H,Pm @ H)-np.eye(n); w=P1 @ rng.standard_normal(n); u=np.linalg.solve(U @ R,w)
    uD=P1 @ U@R @ u; return nrm2(W1,uD)-nrm2(W0,u), nrm2(W0,u)
print("(1'') URu∈range(P1) の u：前提が成れば ‖u_D‖²−‖u‖²=0。Pm の重みの誤差 ε の下")
for n in (12,24):
    for eps in (0.0,1e-3,1e-2):
        v=[row2(n,eps) for _ in range(400)]; pos=sum(a>1e-12*b for a,b in v); mx=max(a/b for a,b in v)
        print("  n=%d ε=%.0e：>0 の割合=%d/400・最大の増加率 (‖u_D‖²−‖u‖²)/‖u‖²=%.2e"%(n,eps,pos,mx))
# (2)(3) 動く 1 次元の空間の 2D 玩具：P(t)=e e^T, e=(cosφ,sinφ), φ=ω t, ω=c/h。y=a e(t)（Py'=0 の曲線）
print("(2) 局所の欠陥 d=P1Pm(y0−y1)−P1Qm(y0−2ym+y1) と、評価の式の 2 項（φ'=ω）")
def e(p): return np.array([np.cos(p),np.sin(p)])
for om in (1.0,10.0,100.0):
    for tau in (1e-3,1e-2):
        t0,tm,t1=0.0,tau/2,tau
        ph=lambda t: om*t+0.5*om**2*t*t; y=lambda t: e(ph(t)); P=lambda t: np.outer(e(ph(t)),e(ph(t)))
        y0,ym,y1=y(t0),y(tm),y(t1); Pm=P(tm);P1=P(t1);I=np.eye(2)
        d=P1 @ Pm @ (y0-y1)-P1 @ (I-Pm) @ (y0-2*ym+y1)
        b1=tau**3/24*om**3; b2=tau**2/4*np.linalg.norm(P1 @ (I-Pm),2)*om**2
        print("  ω=%g τ=%g：‖d‖=%.3e  評価の上界 %.3e（τ³/24 項 %.3e＋τ²/4 項 %.3e）  比 ‖d‖/(τω)³=%.3e"%(om,tau,np.linalg.norm(d),b1+b2,b1,b2,np.linalg.norm(d)/(tau*om)**3))
print("(3) 動く空間：Pz'=Px'+PP'r。2D：z=Px,r=(I−P)x，x=(cosα,sinα) 固定。‖PP'r‖ vs |ω|‖r‖")
for om in (1.0,10.0,100.0,1000.0):
    for a_ in (1e-1,1e-3):
        x=e(a_); t=0.0; p=om*t; ee=e(p); ed=om*np.array([-np.sin(p),np.cos(p)]); P=np.outer(ee,ee); Pd=np.outer(ed,ee)+np.outer(ee,ed)
        r=(np.eye(2)-P) @ x; PPr=P @ Pd @ r
        # Pz' を有限差分で： z(t)=P(t)x
        hh=1e-6; z=lambda s: np.outer(e(om*s),e(om*s)) @ x
        zd=(z(t+hh)-z(t-hh))/(2*hh); Pzd=P @ zd
        print("  ω=%g ‖r‖=%.1e：‖PP'r‖=%.3e  ω‖r‖=%.3e  Pz' の有限差分=%.3e  恒等式 Pz'=Px'+PP'r（x'=0）の差=%.1e"%(om,np.linalg.norm(r),np.linalg.norm(PPr),om*np.linalg.norm(r),np.linalg.norm(Pzd),np.linalg.norm(Pzd-PPr)))
