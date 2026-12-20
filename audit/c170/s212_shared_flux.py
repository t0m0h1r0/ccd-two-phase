# (B)（共有の流束）の最小の確かめ：統合の 1 次元の模型の 1 段（N=32・界面 X=7.8→8.2 が節点 8 を越える・CFL 0.4・厳密な特性線の移流＋ρ_{n+1}-L² 射影・ノート 179 の空間 ψ＋χ）。
# δP_i=∫_{K_i}ρ(Pf−f)（射影によるセルの運動量の変化）・F_{i+½}=∫η_{i+½}ρ(Pf−f)・η_{i+½}=−Σ_{j=i−5}^{i}(I_j−φ̃_j)（φ̃_j=R_hQe_j）。(1) 最終のセルの運動量 ∫_{K_i}ρPf と p*_i+F_{i−½}−F_{i+½} の残差 (2) 一様な場で流束 (3) Σd²/m と損失の比・流束の大きさ (4) 核の支持
import numpy as np, sys, io, contextlib, os
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s208_worst_field as W8
N=W8.N; m=W8.m; delta=0.4; X0,Y0=7.8,0.726*N
def run(a):
    r,KW=a; X1,Y1=X0+delta,Y0+delta; sp=W8.get_sp()
    cuts=list(range(N))+[j+0.5 for j in range(N)]+[X1,Y1]
    pts,wts,mids=W8.pieces(cuts)
    rho=np.array([r if (X1%N<=mm%N<Y1%N) else 1.0 for mm in mids]); idx=np.floor(pts+0.5).astype(int)%N; wr=wts*rho
    V=np.array([W8.basis(x,X1,Y1) for x in pts]); G=(V*wr[:,None]).T@V
    phit=V[:,:N]@sp.Q                       # φ̃_j(x_q)（Q は対称）
    I=np.zeros((len(pts),N)); I[np.arange(len(pts)),idx]=1.0
    def eta(i):
        e=np.zeros(len(pts))
        for j in range(i-5,i+1): e-= (I[:,j%N]-phit[:,j%N])
        xs=pts; d=((xs-(i-2))%N); mask=(d<=5.0+1e-12)           # 台 [x_{i−2},x_{i+3}]（周期）
        return np.where(mask,e,0.0)
    ETA=[eta(i) for i in range(N)]
    out={}
    def step(fq):
        W=np.sqrt(wr); c=np.linalg.lstsq(V*W[:,None],fq*W,rcond=1e-14)[0]; Pf=V@c; rq=Pf-fq
        pstar=np.array([np.sum((wr*fq)[idx==i]) for i in range(N)]); dP=np.array([np.sum((wr*rq)[idx==i]) for i in range(N)])
        F=np.array([np.sum(wr*ETA[i]*rq) for i in range(N)])          # F_{i+½}
        Fm=np.roll(F,1)                                                  # F_{i−½}
        resid=dP-(Fm-F)                                                  # δP_i−(F_{i−½}−F_{i+½})
        pfin=np.array([np.sum((wr*Pf)[idx==i]) for i in range(N)])
        mi=np.array([np.sum(wr[idx==i]) for i in range(N)]); loss=np.sum(wr*rq**2); S=np.sum(dP**2/mi)
        # φ̃ との直交 ∫φ̃_j ρ r（V の部分空間なので ≈0 が前提）
        orth=np.array([np.sum(wr*phit[:,j]*rq) for j in range(N)])
        return dict(pstar=pstar,dP=dP,F=F,resid=resid,pfin=pfin,loss=loss,S=S,orth=orth,Pf=Pf,rq=rq)
    sp_=sp
    for lab,fq in (("一様",np.ones(len(pts))),):
        out[lab]=step(fq)
    f0=lambda x:1+0.5*np.sin(2*np.pi*KW*x/N)+0.25*np.cos(4*np.pi*KW*x/N)
    fq=np.array([f0(x-delta)+5.0*sp.bfun(x,X1,1)+2.0*sp.bfun(x,Y1,2) for x in pts]); out["場"]=step(fq)
    # 核の支持（i=16）
    e=ETA[16]; nz=np.where(np.abs(e)>1e-12)[0]; xs=pts[nz]
    out["supp"]=(xs.min(),xs.max())
    return (r,KW,out)
if __name__=='__main__':
    jobs=[(r,KW) for r in (1e3,1e6) for KW in (1,4,8)]
    with Pool(6) as p: res=p.map(run,jobs,chunksize=1)
    with open('s212_shared_flux.out','w') as f:
        for r,KW,out in res:
            o=out["場"]; u=out["一様"]
            f.write("r=%g KW=%d：(1) max|δP_i−(F_{i−½}−F_{i+½})|=%.3e（max|δP|=%.3e・相対 %.1e）・最終の運動量 ∫ρPf と p*+流束の差の最大差 %.3e（max|p*|=%.3e）｜(2) 一様な場：max|F|=%.2e（max|δP|=%.2e）｜(3) Σd²/m=%.4e・損失=%.4e・比=%.4f・max|F|=%.3e・max|F|/max|p*|=%.2e・max|δP|=%.3e｜(4) η_{16+½} の支持 x∈[%.3f,%.3f]（理論 [14,19]）｜∫φ̃ρr の最大=%.1e\n"%(r,KW,np.abs(o['resid']).max(),np.abs(o['dP']).max(),np.abs(o['resid']).max()/max(np.abs(o['dP']).max(),1e-300),np.abs(o['pfin']-(o['pstar']+np.roll(o['F'],1)-o['F'])).max(),np.abs(o['pstar']).max(),np.abs(u['F']).max(),np.abs(u['dP']).max(),o['S'],o['loss'],o['S']/o['loss'],np.abs(o['F']).max(),np.abs(o['F']).max()/np.abs(o['pstar']).max(),np.abs(o['dP']).max(),out['supp'][0],out['supp'][1],np.abs(o['orth']).max()))
    print("done")
