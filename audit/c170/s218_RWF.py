# C：命題 1 の一般化 RW=F の必要十分条件と構成（乱数の E・F で確認）＋ノート 181 の 3 点の塊の R（局所・支持）
import numpy as np, sympy as sp
rng=np.random.default_rng(0)
n,m=17,4
W=rng.standard_normal((n,m)); A=rng.standard_normal((n,n)); E=A+A.T
# 条件 WᵀF+FᵀW=WᵀEW を満たす F を作る：F=F0+W·Y（Y の対称成分を調整）
F0=rng.standard_normal((n,m))
G=W.T@W; Gi=np.linalg.inv(G)
Mneed=W.T@E@W-(W.T@F0+F0.T@W)          # 対称
# F=F0+W G⁻¹ (Mneed/2) ⇒ WᵀF+FᵀW=WᵀF0+F0ᵀW+Mneed
F=F0+W@Gi@(Mneed/2)
print("条件残差",np.abs(W.T@F+F.T@W-W.T@E@W).max())
Pi=W@Gi@W.T; Pc=np.eye(n)-Pi; Wp=Gi@W.T
D=E-F@Wp-(F@Wp).T
S=Pi@D+0.5*Pc@D
R=F@Wp+S@Pc
print("R+Rᵀ−E",np.abs(R+R.T-E).max()," RW−F",np.abs(R@W-F).max())
# 必要性：条件を破る F では解が無い（RW=F・R+Rᵀ=E を最小二乗で解いた残差）
F_bad=F.copy(); F_bad[:,0]+=0.3*W[:,1]
res=np.linalg.lstsq(np.vstack([np.kron(W.T,np.eye(n)), np.kron(np.eye(n),np.eye(n))+np.kron(np.eye(n),np.eye(n))[:, :]*0]),np.zeros(1),rcond=None) if False else None
# 必要条件の破れを直接：WᵀRW=WᵀF なので sym(WᵀF)=½WᵀEW が要る
print("破れた F の条件残差",np.abs(W.T@F_bad+F_bad.T@W-W.T@E@W).max()," （>0 ⇒ R が無い）")
# F=0 の特殊：R=(E+ΠE−EΠ)/2 と同じか
Fz=np.zeros((n,m)); Wc=W; Ec=E-W@Gi@W.T@E@W@Gi@W.T   # ΠEΠ を除く：WᵀEcW=0
Wp=Gi@W.T; D0=Ec; R0=(Pi@D0+0.5*Pc@D0)@Pc
R1=(Ec+Pi@Ec-Ec@Pi)/2
print("F=0・WᵀEW=0：構成の差",np.abs(R0-R1).max())
