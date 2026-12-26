# C：#482 B 7886612206：中点の射影の予測の誤差 E の式（P E P=−P E² P・効きは O(‖E‖²+τ‖E‖)）と、エネルギーの 1 次との関係。小さい行列（方式なし）。
import numpy as np
rng=np.random.default_rng(5)
def expm(X):
    w,V=np.linalg.eig(X); return ((V*np.exp(w)) @ np.linalg.inv(V)).real
n,k=12,4
Q0,_=np.linalg.qr(rng.standard_normal((n,n))); V0=Q0[:,:k]; P0=V0 @ V0.T
Om=rng.standard_normal((n,n)); Om=(Om-Om.T)/np.sqrt(n)     # 反対称の生成子（空間を回す。等長）
S=rng.standard_normal((n,n)); S=(S-S.T)/np.sqrt(n)
def step(tau,eps,mode,u,Wd=None):
    U=expm(tau*Om); H=expm(tau*Om/2)               # 全歩・半歩の輸送（W=I の等長）
    Pm=H @ P0 @ H.T; P1=U @ P0 @ U.T
    if mode=='rot':                                  # 空間の予測の誤差：Pm̃=e^{εS}Pm e^{−εS}（W=I の直交射影のまま）
        T=expm(eps*S); Pt=T @ Pm @ T.T
    elif mode=='wt':                                 # 空間は正しく、重みの予測が違う：W̃-直交射影
        Wt=np.eye(n)+eps*Wd; Vm=H @ V0; Pt=Vm @ np.linalg.solve(Vm.T @ Wt @ Vm,Vm.T @ Wt)
    else: Pt=Pm
    E=Pt-Pm
    R=2*np.linalg.solve(H,Pt @ H)-np.eye(n)
    uD=P1 @ U@R @ u
    return uD,U @ u,E,Pm,Pt
W0=rng.standard_normal((n,n)); Wd=W0 @ W0.T/n
print("(0) 恒等式 PEP=−PE²P（Pm̃ が冪等な時）：")
for mode in ('rot','wt'):
    uD,ex,E,Pm,Pt=step(0.1,1e-2,mode,P0 @ rng.standard_normal(n),Wd)
    print("  %s：‖PEP+PE²P‖=%.1e（‖PEP‖=%.1e・‖E‖=%.1e・‖PE²P‖=%.1e）／冪等の残り ‖Pt²−Pt‖=%.1e"%(mode,np.linalg.norm(Pm @ E@Pm+Pm @ E@E @ Pm),np.linalg.norm(Pm @ E@Pm),np.linalg.norm(E),np.linalg.norm(Pm @ E@E @ Pm),np.linalg.norm(Pt @ Pt-Pt)))
print("(1) 精度 ‖u_D−Uu‖/‖u‖（u は空間の中・正しい中点の射影なら 0）と エネルギー (‖u_D‖²−‖u‖²)/‖u‖²")
for mode in ('rot','wt'):
    for eps in (1e-1,1e-2,1e-3):
        row=[]
        for tau in (0.2,0.1,0.05,0.025):
            accs=[];ens=[]
            for _ in range(30):
                u=P0 @ rng.standard_normal(n); uD,ex,E,Pm,Pt=step(tau,eps,mode,u,Wd)
                accs.append(np.linalg.norm(uD-ex)/np.linalg.norm(u)); ens.append((uD @ uD-u @ u)/(u @ u))
            row.append((np.mean(accs),np.max(ens)))
        print("  %s ε=%.0e：τ=0.2/0.1/0.05/0.025 の 精度=%s ／ エネルギー最大=%s"%(mode,eps,"/".join("%.2e"%a for a,_ in row),"/".join("%+.1e"%e for _,e in row)))
# ε=0 の行（既知の答え）
uD,ex,E,Pm,Pt=step(0.1,0,'none',P0 @ rng.standard_normal(n)); print("道具の行 ε=0：精度 %.1e"%np.linalg.norm(uD-ex))
print("(2) u が空間の外の成分 η を持つ（P0u+η(I−P0)w）：エネルギーの最大 (‖u_D‖²−‖u‖²)/‖u‖²（30 本）と精度（目標 U P0 u）。τ=0.05")
for mode in ('rot','wt'):
    for eps in (1e-2,1e-3):
        out=[]
        for eta in (0.0,0.01,0.1,1.0):
            ens=[];accs=[]
            for _ in range(60):
                u=P0 @ rng.standard_normal(n)+eta*(np.eye(n)-P0) @ rng.standard_normal(n)
                uD,ex,E,Pm,Pt=step(0.05,eps,mode,u,Wd); U=expm(0.05*Om)
                ens.append((uD @ uD-u @ u)/(u @ u)); accs.append(np.linalg.norm(uD-U @ P0 @ u)/np.linalg.norm(u))
            out.append("η=%g：エネルギー最大 %+.1e・精度 %.1e"%(eta,max(ens),np.mean(accs)))
        print("  %s ε=%.0e："%(mode,eps)+" ／ ".join(out))
