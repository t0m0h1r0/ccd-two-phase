# S 対 G2 の最小固有値の位相依存（m=3・r=1e6・N=32）：X=8+θ_X・Y=24+θ_Y を動かす（一度の起動：multiprocessing）
import numpy as np, sys, io, contextlib, os
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
from scipy.linalg import eigh
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    from s190_exception12_1d import build
N=32
def job(a):
    tx,ty,r,m=a
    sp,pts,wts,rho,Psi,C,M,G1,G2,hv=build(N,8+tx,24+ty,r,m)
    Muu=M[:N,:N]; Mcc=M[N:,N:]; Mcu=M[N:,:N]; S=Muu-Mcu.T @ np.linalg.solve(Mcc,Mcu); S=0.5*(S+S.T); e=eigh(S,G2,eigvals_only=True)
    return (tx,ty,r,m,e.min(),e.max())
if __name__=='__main__':
    th=[0.05,0.2,0.35,0.5,0.65,0.8,0.95]
    jobs=[(tx,ty,r,3) for tx in th for ty in th for r in (1e3,1e6)]
    with Pool(16) as p: res=p.map(job,jobs)
    with open('s194_phase.out','w') as f:
        for tx,ty,r,m,lo,hi in res: f.write("θ_X=%.2f θ_Y=%.2f r=%g m=%d：最小 %.3e 最大 %.3f\n"%(tx,ty,r,m,lo,hi))
    import collections
    print("r=1e6：θ_X 行・θ_Y 列の最小固有値（m=3）")
    for tx in th: print("  θ_X=%.2f："%tx+" ".join("%.1e"%[x for x in res if x[0]==tx and x[1]==ty and x[2]==1e6][0][4] for ty in th))
    print("r=1e3：")
    for tx in th: print("  θ_X=%.2f："%tx+" ".join("%.1e"%[x for x in res if x[0]==tx and x[1]==ty and x[2]==1e3][0][4] for ty in th))
