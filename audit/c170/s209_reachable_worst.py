# B 受け：f を T V_n（前の段の空間を厳密な特性線で移した集合）に限った (i′) sup E_min(p(f))/E(f)・(ii′) 制約つきの射影の sup E(u_c)/E(f)（参考：(0′) sup E(Pf)/E(f)）。ノート 179 の空間（ψ＋χ・m=3・N=32）・CFL 0.4 の 1 段・3 配置（＋膜が節点を越える 1 配置）・r=1・1e3・1e6。
# f=u(x−δ)（u∈V_n）を ρ_{n+1} で正規直交化した座標 z（QR）で、各量を一般化固有値の最大（行列の最大固有値）で。
import numpy as np, sys, io, contextlib, os
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
from scipy.linalg import qr, svd
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s208_worst_field as W8
N=W8.N; m=W8.m; delta=0.4
def run(cfg):
    name,X0,Y0,r=cfg
    X1,Y1=X0+delta,Y0+delta
    cuts=list(range(N))+[j+0.5 for j in range(N)]+[(j+delta) for j in range(N)]+[X1,Y1]
    pts,wts,mids=W8.pieces(cuts)
    rho=np.array([r if (X1%N<=mm%N<Y1%N) else 1.0 for mm in mids]); idx=np.floor(pts+0.5).astype(int)%N
    V1=np.array([W8.basis(x,X1,Y1) for x in pts]); Vs=np.array([W8.basis((x-delta)%N,X0,Y0) for x in pts])
    wr=wts*rho; Wh=np.sqrt(wr)
    G=(V1*wr[:,None]).T @ V1; C=np.array([[np.sum((wr*V1[:,a])[idx==i]) for a in range(V1.shape[1])] for i in range(N)])
    # f∈T V_n の ρ_{n+1} 正規直交座標：Vs の列を列ノルムで正規化→QR（ランクを見て落とす）
    cn=np.sqrt(np.sum(wr[:,None]*Vs**2,axis=0)); Vsn=Vs/cn
    U,S,Vt=svd(Vsn*Wh[:,None],full_matrices=False); keep=S>1e-13*S[0]; rk=int(keep.sum())
    Fq=(Vsn @ Vt.T[:,keep])/S[keep]          # nq×rk：f の列（正規直交：∫ρ f_a f_b=δ_ab）
    # 各 f_z の運動量 p=Bz・制約なしの射影の係数 c_P=G⁻¹H z・制約つき c_c
    Hm=(V1*wr[:,None]).T @ Fq; Bm=np.array([[np.sum((wr*Fq[:,a])[idx==i]) for a in range(rk)] for i in range(N)])
    cP=np.linalg.solve(G,Hm)
    CGC=C @ np.linalg.solve(G,C.T); CGC=0.5*(CGC+CGC.T); GiCt=np.linalg.solve(G,C.T)
    cC=cP-GiCt @ np.linalg.solve(CGC,C @ cP-Bm)
    E_P=0.5*np.einsum('ia,ij,ja->a',cP,G,cP); 
    A0=cP.T @ G @ cP; A2=cC.T @ G @ cC; A1=Bm.T @ np.linalg.solve(CGC,Bm)     # 2E=zᵀ(.)z（E(f)=½|z|²）
    s0=np.linalg.eigvalsh(0.5*(A0+A0.T)).max(); s1=np.linalg.eigvalsh(0.5*(A1+A1.T)).max(); s2=np.linalg.eigvalsh(0.5*(A2+A2.T)).max()
    # 誤差：制約つきの余分 ‖u_c−Pf‖²_ρ=δcᵀGδc の最大（f の ρ-ノルム 1 に対し）
    dc=cC-cP; Ad=dc.T @ G @ dc; sd=np.linalg.eigvalsh(0.5*(Ad+Ad.T)).max()
    # 運動量の一致（制約つき）：max‖C c_c−p‖
    res=np.abs(C @ cC-Bm).max()
    return (name,r,rk,s0,s1,s2,sd,res)
if __name__=='__main__':
    cfgs=[]
    for r in (1.0,1e3,1e6):
        cfgs+=[("離れた 2 界面（X=7.8→8.2 が節点 8 を越える）",7.8,0.726*N,r),("格子点一致の出発（X=8.0→8.4・Y=24→24.4）",8.0,24.0,r),("膜 δ=1/8・節点を越えない（X=12.25・Y=12.375）",12.25,12.375,r),("膜 δ=1/8・節点 13 が膜の中を通る（X=12.8→13.2）",12.8,12.925,r)]
    with Pool(12) as p: res=p.map(run,cfgs,chunksize=1)
    with open('s209_reachable_worst.out','w') as f:
        for name,r,rk,s0,s1,s2,sd,resd in res:
            f.write("%s r=%g：独立な f の数 %d｜(0′) sup E(Pf)/E(f)=%.12f｜(i′) sup E_min/E(f)=%.12f｜(ii′) sup E(u_c)/E(f)=%.12f｜sup ‖u_c−Pf‖²/‖f‖²=%.3e｜制約の残差 %.1e\n"%(name,r,rk,s0,s1,s2,sd,resd))
    print("done")
