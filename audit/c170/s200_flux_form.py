# S-δ5：CCD の 2 行目は「流束の差」の式か：z²_j=ĝ_{j+½}−ĝ_{j−½}・ĝ_{j+½}=4(u_{j+1}−u_j)−(3/2)(z¹_j+z¹_{j+1})+(1/6)(z²_{j+1}−z²_j)（両隣の持ち上げた変数 (u,z¹,z²) だけ）。ライブラリの 2 行目の係数から導出：
#   z²_j−(1/8)(z²_{j+1}+z²_{j−1})+(9/8)(z¹_{j+1}−z¹_{j−1})−3(u_{j+1}−2u_j+u_{j−1})=0 ⇒ (3/4)z²_j=[F_{j+½}−F_{j−½}]・F_{j+½}=−(9/8)(z¹_j+z¹_{j+1})+3(u_{j+1}−u_j)+(1/8)(z²_{j+1}−z²_j)・ĝ=(4/3)F。
import numpy as np, sys
sys.path.insert(0,'.')
from s172_closure_alpha import build_AB
N=32; A,B=build_AB(N); Z=-np.linalg.solve(A,B); D1=Z[0::2]; D2=Z[1::2]
rng=np.random.default_rng(0); u=rng.normal(size=N); z1=D1 @ u; z2=D2 @ u
g=4*(np.roll(u,-1)-u)-1.5*(z1+np.roll(z1,-1))+(np.roll(z2,-1)-z2)/6          # ĝ_{j+½}
res=z2-(g-np.roll(g,1))
print("(1) z²_j=ĝ_{j+½}−ĝ_{j−½} の恒等式（ランダムな u・N=32）：最大の差 %.1e（|z²|max=%.2f）"%(np.abs(res).max(),np.abs(z2).max()))
# ĝ の精度：u=sin(2πx/N)（k=2π/N 波数）で ĝ_{j+½}（h=1）対 面の微分 u′(x_{j+½})
for n in (16,32,64,128):
    A,B=build_AB(n); Zn=-np.linalg.solve(A,B); x=np.arange(n); kk=2*np.pi*2/n
    uu=np.sin(kk*x); z1n=Zn[0::2] @ uu; z2n=Zn[1::2] @ uu
    gg=4*(np.roll(uu,-1)-uu)-1.5*(z1n+np.roll(z1n,-1))+(np.roll(z2n,-1)-z2n)/6
    ex=kk*np.cos(kk*(x+0.5)); print("    N=%d（2 波長）：|ĝ−u′(x_{j+½})|max=%.3e"%(n,np.abs(gg-ex).max()))
# 散逸の局所の符号：−Σu_jz²_j=Σĝ_{j+½}(u_{j+1}−u_j)（大域に ≥0）・面ごとの項 ĝΔu の符号（ランダムな u で負の面の割合）
dis_face=g*(np.roll(u,-1)-u); print("(2) −uᵀz²=%.4f=Σĝ·Δu=%.4f・面ごとの ĝΔu が負の面の割合 %.2f（局所には非負でない）"%(-(u @ z2),dis_face.sum(),(dis_face<0).mean()))
# 完全平方：−uᵀD₂u=‖D₁u‖²+‖Ru‖²・R=√15(hRQ 5 点 1,−4,6,−4,1)/180 Q⁻¹（局所の 2 乗和：持ち上げた変数 z¹ と w=RQ a）
S=np.roll(np.eye(N),1,axis=1); Si=np.roll(np.eye(N),-1,axis=1)
Q=(24*np.eye(N)+10*(S+Si)+(S @ S+Si @ Si)/2)/45; RQ=np.sqrt(15)/180*(6*np.eye(N)-4*(S+Si)+(S @ S+Si @ Si)); R=RQ @ np.linalg.inv(Q)
print("(3) −D₂=D₁ᵀD₁+RᵀR の差 %.1e・−uᵀD₂u=%.6f＝‖D₁u‖²+‖Ru‖²=%.6f（局所の 2 乗和：z¹_j² と (RQa)_j²、a=Q⁻¹u）"%(np.abs(-D2-(D1.T @ D1+R.T @ R)).max(),-(u @ z2),np.sum(z1**2)+np.sum((R @ u)**2)))
