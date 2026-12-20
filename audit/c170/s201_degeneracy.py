# その 170：C の主が成った時の次＝退化の最小の反例探し：新しい χ̂（J_h で局所化）の列と節点の基底 ψ の一次独立と条件数。2 界面の接近（短い重い帯 Y−X）・格子点一致・±1e-7h・r=1 と 1e6。
import numpy as np, sys, io, contextlib, os
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s199_localization as L
    from s190_exception12_1d import build
N=L.N
def job(a):
    X,Y,r,m,ph=a
    sp,pts,wts,rho,Psi,Cn,M,G1,G2,hv=build(N,X,Y,r,0)
    cols=[]
    for s in (X,Y):
        for k in range(1,m+1): cols.append(np.array([L.chi_new(x,k,s,'right') for x in pts]))
    C=np.array(cols).T; C=C/np.sqrt(np.sum((wts*rho)[:,None]*C*C,axis=0))      # ρ の L² で規格化（列ごと）
    V=np.hstack([Psi,C]); W=np.sqrt(wts*rho); sv=np.linalg.svd(V*W[:,None],compute_uv=False)
    # 新の χ̂ の列だけの一次独立：C を ψ に直交化した後の最小特異値（Schur の対角 C−BᵀA⁻¹B の最小固有値）
    A=(Psi*(wts*rho)[:,None]).T @ Psi; B=(Psi*(wts*rho)[:,None]).T @ C; Cc=(C*(wts*rho)[:,None]).T @ C
    S=Cc-B.T @ np.linalg.solve(A,B); ev=np.linalg.eigvalsh(0.5*(S+S.T))
    return (X,Y,r,m,ph,sv.max()/sv.min(),ev.min(),ev.max())
if __name__=='__main__':
    jobs=[]
    for ph,x0 in (("一般",8.37),("一致",8.0),("一致+1e-7",8.0+1e-7),("一致−1e-7",8.0-1e-7)):
        for w in (0.3,0.8,1.5,2.5,4.0,6.0,10.0):
            for r in (1.0,1e6):
                for m in (1,3):
                    jobs.append((x0,x0+w,r,m,ph))
    with Pool(16) as p: res=p.map(job,jobs)
    with open('s201_degeneracy.out','w') as f:
        for X,Y,r,m,ph,cond,lo,hi in res: f.write("位相=%s 帯の幅=%.1f r=%g m=%d：cond₂(基底)=%.3e・列を ψ に直交化した後の最小固有値 %.3e・最大 %.3e\n"%(ph,Y-X,r,m,cond,lo,hi))
    print("done",len(res))
