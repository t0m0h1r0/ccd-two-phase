# 切り分け（s210 の続き）：滑らかな節点だけ／界面関数だけ。元：B の判断：滑らかな部分空間（波長 ≥4 セル：節点の係数が Fourier 波数 k≤N/4=8 の実モード 17 個＋界面関数 6 個＝23 次元）での (i′) sup E_min/E(f)・(ii′) sup E(u_c)/E(f)（線 ≤1+1e-12）。s209 と同じ 1 段（CFL 0.4・N=32・配置 4・r=1/1e3/1e6）。波長 ≥6（k≤5）・≥8（k≤4）も参考に。
import numpy as np, sys, io, contextlib, os
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
from scipy.linalg import svd
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s208_worst_field as W8
N=W8.N; m=W8.m; delta=0.4
def fourier(kmax):
    x=np.arange(N); cols=[np.ones(N)]
    for k in range(1,kmax+1): cols+= [np.cos(2*np.pi*k*x/N),np.sin(2*np.pi*k*x/N)]
    return np.array(cols).T
def run(cfg):
    name,X0,Y0,r=cfg; X1,Y1=X0+delta,Y0+delta
    cuts=list(range(N))+[j+0.5 for j in range(N)]+[(j+delta) for j in range(N)]+[X1,Y1]
    pts,wts,mids=W8.pieces(cuts)
    rho=np.array([r if (X1%N<=mm%N<Y1%N) else 1.0 for mm in mids]); idx=np.floor(pts+0.5).astype(int)%N
    V1=np.array([W8.basis(x,X1,Y1) for x in pts]); Vs=np.array([W8.basis((x-delta)%N,X0,Y0) for x in pts])
    wr=wts*rho; Wh=np.sqrt(wr)
    G=(V1*wr[:,None]).T @ V1; C=np.array([[np.sum((wr*V1[:,a])[idx==i]) for a in range(V1.shape[1])] for i in range(N)])
    CGC=C @ np.linalg.solve(G,C.T); CGC=0.5*(CGC+CGC.T); GiCt=np.linalg.solve(G,C.T)
    out=[]
    for kmax in ('nodal8','nodal4','chi'):          # 節点の滑らかな部分だけ（界面関数 0）／界面関数だけ（節点 0）
        if kmax=='chi': Sm=np.zeros((N+2*m,2*m)); Sm[N:,:]=np.eye(2*m)
        elif kmax.startswith('nodal'):
            F=fourier(int(kmax[5:])); Sm=np.zeros((N+2*m,F.shape[1])); Sm[:N,:]=F
        else:
            F=fourier(kmax); Sm=np.zeros((N+2*m,F.shape[1]+2*m)); Sm[:N,:F.shape[1]]=F; Sm[N:,F.shape[1]:]=np.eye(2*m)
        Vk=Vs @ Sm; cn=np.sqrt(np.sum(wr[:,None]*Vk**2,axis=0)); Vkn=Vk/cn
        U,S,Vt=svd(Vkn*Wh[:,None],full_matrices=False); keep=S>1e-13*S[0]; rk=int(keep.sum())
        Fq=(Vkn @ Vt.T[:,keep])/S[keep]
        Hm=(V1*wr[:,None]).T @ Fq; Bm=np.array([[np.sum((wr*Fq[:,a])[idx==i]) for a in range(rk)] for i in range(N)])
        cP=np.linalg.solve(G,Hm); cC=cP-GiCt @ np.linalg.solve(CGC,C @ cP-Bm)
        A0=cP.T @ G @ cP; A2=cC.T @ G @ cC; A1=Bm.T @ np.linalg.solve(CGC,Bm)
        ev=lambda A: np.linalg.eigvalsh(0.5*(A+A.T)).max()
        out.append((kmax,rk,ev(A0),ev(A1),ev(A2)))
    return (name,r,out)
if __name__=='__main__':
    cfgs=[]
    for r in (1.0,1e3,1e6):
        cfgs+=[("離れた 2 界面（X=7.8→8.2 が節点 8 を越える）",7.8,0.726*N,r),("格子点一致の出発（X=8.0→8.4）",8.0,24.0,r),("膜 δ=1/8・節点を越えない（X=12.25）",12.25,12.375,r),("膜 δ=1/8・節点 13 が膜の中を通る（X=12.8→13.2）",12.8,12.925,r)]
    with Pool(12) as p: res=p.map(run,cfgs,chunksize=1)
    with open('s211_nodal_vs_chi.out','w') as f:
        for name,r,out in res:
            for kmax,rk,s0,s1,s2 in out:
                f.write("%s r=%g｜k≤%s（次元 %d）：(0′) sup E(Pf)/E(f)=%.12f｜(i′) sup E_min/E(f)=%.12f｜(ii′) sup E(u_c)/E(f)=%.12f\n"%(name,r,kmax,rk,s0,s1,s2))
    print("done")
