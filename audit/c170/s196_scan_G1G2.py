# B 7804357160 順 2：Schur 補行列 S=A−BC⁻¹Bᵀ（A＝節点の値の座標の質量・C＝界面関数のブロック・B＝連成）と G2（セルの質量 diag ∫_{C_i}ρ）の一般化固有値の最大・最小（別々に）。(iii) の走査：N=16・32・64・位相 4・関数 0〜3 個（界面ごと）・r=1〜1e6。
# 1 つの起動で全部流す（multiprocessing）・結果は s196_scan_G1G2.out に書く。
import numpy as np, sys, io, contextlib, itertools, time
from multiprocessing import Pool
from scipy.linalg import eigh
sys.path.insert(0,'.')
import os
os.environ['OMP_NUM_THREADS']='1'
with contextlib.redirect_stdout(io.StringIO()):
    from s190_exception12_1d import build
PH=lambda N:[("一般",0.237*N,0.726*N),("一致",N/4,3*N/4),("一致−1e-7",N/4-1e-7,3*N/4+1e-7),("一致+1e-7",N/4+1e-7,3*N/4-1e-7)]
RS=[1,10,100,1e3,1e4,1e5,1e6]
def job(a):
    N,ph,X,Y,m=a; out=[]
    for r in RS:
        sp,pts,wts,rho,Psi,C,M,G1,G2,hv=build(N,X,Y,r,m)
        Muu=M[:N,:N]
        if m>0:
            Mcc=M[N:,N:]; Mcu=M[N:,:N]; S=Muu-Mcu.T @ np.linalg.solve(Mcc,Mcu); S=0.5*(S+S.T)
            Bt1=Mcu @ np.ones(N); T=np.eye(N+Mcc.shape[0]); T[N:,:N]=np.linalg.solve(Mcc,Mcu); cT=np.linalg.cond(T)
        else: S=Muu; Bt1=np.zeros(0); cT=1.0
        e=eigh(S,G2,eigvals_only=True); e1=eigh(S,G1,eigvals_only=True)
        out.append((N,ph,m,r,e.min(),e.max(),e1.min(),e1.max(),cT))
    return out
if __name__=='__main__':
    t0=time.time()
    jobs=[(N,ph,X,Y,m) for N in (16,32,64) for (ph,X,Y) in PH(N) for m in (0,1,2,3)]
    with Pool(8) as p: res=p.map(job,jobs,chunksize=1)
    with open('s196_scan_G1G2.out','w') as f:
        for out in res:
            for (N,ph,m,r,lo,hi,l1,h1,cT) in out:
                f.write("N=%d 位相=%s 関数=%d r=%g：S 対 G2：最小 %.4e・最大 %.4e｜S 対 G1：最小 %.4e・最大 %.4e｜cond₂(T)=%.3e\n"%(N,ph,m,r,lo,hi,l1,h1,cT))
        f.write("経過 %.0f 秒\n"%(time.time()-t0))
    print("done %.0f s"%(time.time()-t0))
