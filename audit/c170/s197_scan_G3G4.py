# B 7807900012：G3＝diag(m_j^lump)（m_j^lump=Σ_kM_jk=∫ρψ_j）・G4＝diag(M_jj) と S の一般化固有値の最大・最小（同じ 336 行）。先に m_j^lump>0 を全ての行で。線（流す前に固定）：全行で最小≥1e-2 かつ最大≤1e2 なら「この走査の範囲で一様」。
import numpy as np, sys, io, contextlib, time, os
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
from scipy.linalg import eigh
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    from s190_exception12_1d import build
PH=lambda N:[("一般",0.237*N,0.726*N),("一致",N/4,3*N/4),("一致−1e-7",N/4-1e-7,3*N/4+1e-7),("一致+1e-7",N/4+1e-7,3*N/4-1e-7)]
RS=[1,10,100,1e3,1e4,1e5,1e6]
def job(a):
    N,ph,X,Y,m=a; out=[]
    for r in RS:
        sp,pts,wts,rho,Psi,C,M,G1,G2,hv=build(N,X,Y,r,m)
        A=M[:N,:N]
        if m>0:
            Mcc=M[N:,N:]; Mcu=M[N:,:N]; S=A-Mcu.T @ np.linalg.solve(Mcc,Mcu); S=0.5*(S+S.T)
        else: S=A
        lump=A.sum(axis=1); direct=np.array([np.sum(wts*rho*Psi[:,j]) for j in range(N)])   # ∫ρψ_j（直接）
        diff=np.abs(lump-direct).max()/np.abs(direct).max()
        d4=np.diag(A).copy()
        res=[N,ph,m,r,lump.min(),diff]
        if lump.min()>0: e3=eigh(S,np.diag(lump),eigvals_only=True); res+= [e3.min(),e3.max()]
        else: res+=[np.nan,np.nan]
        e4=eigh(S,np.diag(d4),eigvals_only=True); res+=[e4.min(),e4.max()]
        out.append(tuple(res))
    return out
if __name__=='__main__':
    t0=time.time()
    jobs=[(N,ph,X,Y,m) for N in (16,32,64) for (ph,X,Y) in PH(N) for m in (0,1,2,3)]
    with Pool(16) as p: res=p.map(job,jobs,chunksize=1)
    with open('s197_scan_G3G4.out','w') as f:
        for out in res:
            for (N,ph,m,r,lmin,diff,l3,h3,l4,h4) in out:
                f.write("N=%d 位相=%s 関数=%d r=%g：min m_lump=%.4e（行和と∫ρψ の相対差 %.1e）｜S 対 G3：最小 %.4e・最大 %.4e｜S 対 G4：最小 %.4e・最大 %.4e\n"%(N,ph,m,r,lmin,diff,l3,h3,l4,h4))
        f.write("経過 %.0f 秒\n"%(time.time()-t0))
    print("done %.0f s"%(time.time()-t0))
