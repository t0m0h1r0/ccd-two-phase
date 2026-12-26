# C：D 7885438816「ρ の道」：対の形の曲率 κ̃ と B の条件数を ρ の節点（ds/dℓ=ρ(n)/h，ρ=1+(√2−1)(2nxny)²）で測る小さい計算。自前の実装（s249 の build を使う）。CCD の結果ではない。
import sys; sys.argv=[sys.argv[0]]
exec(open('s249_pair_form.py').read().split("if __name__=='__main__':")[0])
import numpy as np
def brentq(f,a,b):
    for _ in range(200):
        m=(a+b)/2
        if f(a)*f(m)<=0: b=m
        else: a=m
    return (a+b)/2
def circ_nodes(NG,mode,par):
    j=np.arange(NG)
    if mode=='eps':
        th=2*np.pi*(j+par*NG/(2*np.pi)*np.sin(2*np.pi*j/NG))/NG
    elif mode=='rho':
        a=np.sqrt(2)-1
        # s(θ)=∫0^θ (1+a sin²2θ)dθ ; 節点は s を等分
        s=lambda t: t*(1+a/2)-a*np.sin(4*t)/8
        L=s(2*np.pi); th=np.array([brentq(lambda t:s(t)-L*k/NG-par*0,0,2*np.pi) if k>0 else 0.0 for k in range(NG)])
    return th
def meas(NG,mode,par,dn=0.0,dt=0.0,R=1.0):
    th=circ_nodes(NG,mode,par); p=np.stack([R*np.cos(th),R*np.sin(th)],1)
    Mi=np.array([[per(np.array([float(i)]),j,NG)[0] for j in range(NG)] for i in range(NG)])   # X(i)=Σ c_j φ̃(i−j)=節点の点 p_i（補間）
    c=np.linalg.solve(Mi,p)
    G=build(NG,c,dn,dt); B=G['B']; sv=np.linalg.svd(B,compute_uv=False)
    tau=G['Xp']/np.hypot(G['Xp'][0],G['Xp'][1])
    dL=np.zeros((NG,2))
    for j in range(NG): dL[j]=[np.sum(G['wt']*tau[0]*G['dPhi'][j]),np.sum(G['wt']*tau[1]*G['dPhi'][j])]
    y=np.linalg.solve(B.T,dL.reshape(-1)); kt=y[:NG]; vs=y[NG:]
    kap=(G['Mn'].T @ kt)       # κ̃(σ)=Σ κ̃_m μ_m(σ)
    # 離散の曲線の点ごとの曲率（スプラインの X',X''）
    Xn=G['X']; kh=None
    return dict(cond=sv.max()/sv.min(),smin=sv.min(),kt=kt,kap=kap,vs=np.abs(vs).max(),G=G,R=R)
if __name__=='__main__':
    # 道具の行（単独）：ε 配置で D の表（7885230433）の行を再現：cond 125/148/174, 151/190/236 ・ max|κ̃−1|（R=1：κ̃ は曲率 1）
    for NG in (16,32):
        for eps in (0.0,0.17,0.3):
            m=meas(NG,'eps',eps); print("道具の行 ε N=%d ε=%.2f：cond(B)=%.0f・max|κ̃(σ)−1|=%.2e・max|ς|=%.2e"%(NG,eps,m['cond'],abs(m['kap']-1).max(),m['vs']),flush=True)
    # 本体：ρ の節点
    for NG in (16,32,64):
        m=meas(NG,'rho',0); th=circ_nodes(NG,'rho',0)
        print("ρ の節点 N=%d：cond(B)=%.0f・max|κ̃(σ)−1|=%.2e・(κ̃ の係数 最小〜最大)=%.6f〜%.6f・max|ς|=%.2e・節点の角の間隔 最小/最大=%.3f/%.3f"%(NG,m['cond'],abs(m['kap']-1).max(),m['kt'].min(),m['kt'].max(),m['vs'],np.diff(np.append(th,2*np.pi)).min()/(2*np.pi/NG),np.diff(np.append(th,2*np.pi)).max()/(2*np.pi/NG)),flush=True)
