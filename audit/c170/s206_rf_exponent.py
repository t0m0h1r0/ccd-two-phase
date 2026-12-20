# r_f≥1e3 で巾が 1 つ下がる理由：λ₁≈N(B₃)/‖c‖²（N＝‖(I−P_ρ)B₃‖²_ρ・‖c‖²＝正規化した列の係数のノルム²）の分子と分母を別々に（厳密な有理数→mpmath 80 桁・配置 A）。B₂ も同様。
import sys, io, contextlib, os
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
from fractions import Fraction as F
import mpmath as mp
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
mp.mp.dps=80
N=E.N
def job(a):
    p,rf=a; w=F(1,2**p); s1=F(12)+F(1,4); s2=s1+w
    G=E.build_system(s1,s2,F(rf),3); m=3; ncol=N+2*m
    Gm=mp.matrix(ncol,ncol)
    for i in range(ncol):
        for j in range(ncol): Gm[i,j]=mp.mpf(G[i][j].numerator)/mp.mpf(G[i][j].denominator)
    A=mp.matrix(N,N); B=mp.matrix(N,6); C=mp.matrix(6,6)
    for i in range(N):
        for j in range(N): A[i,j]=Gm[i,j]
        for j in range(6): B[i,j]=Gm[i,N+j]
    for i in range(6):
        for j in range(6): C[i,j]=Gm[N+i,N+j]
    X=mp.matrix(N,6)
    for j in range(6):
        col=mp.matrix(N,1)
        for i in range(N): col[i]=B[i,j]
        sol=mp.lu_solve(A,col)
        for i in range(N): X[i,j]=sol[i]
    S=C-B.T*X
    wf=mp.mpf(w.numerator)/mp.mpf(w.denominator)
    # 列の並び：s₁:k=1,2,3・s₂:k=1,2,3。B₂・B₃ の係数
    b2=mp.matrix([-wf/2,1,0,-wf/2,-1,0]); b3=mp.matrix([-wf**2/6,0,1,-wf**2/3,-wf,-1])
    out=[]
    for nm,c in (("B3",b3),("B2",b2)):
        Nn=(c.T*S*c)[0]            # ‖(I−P_ρ)B‖²_ρ
        Bn2=(c.T*C*c)[0]            # ‖B‖²_ρ（射影しない）
        cn=sum(c[i]**2*C[i,i] for i in range(6))   # ‖c‖²（正規化した列の係数：c_i·n_i）
        out.append((nm,mp.nstr(Nn,6),mp.nstr(Bn2,6),mp.nstr(cn,6),mp.nstr(Nn/cn,6)))
    return (p,rf,out)
if __name__=='__main__':
    jobs=[(p,rf) for p in (5,6,7,8,9) for rf in (1,1000,10**6)]
    with Pool(16) as pool: res=pool.map(job,jobs,chunksize=1)
    with open('s206_rf_exponent.out','w') as f:
        for p,rf,out in res:
            for nm,Nn,Bn2,cn,lam in out: f.write("w=2^-%d r_f=%g %s：N=‖(I−P)B‖²_ρ=%s・‖B‖²_ρ=%s・‖c‖²=%s・N/‖c‖²=%s\n"%(p,rf,nm,Nn,Bn2,cn,lam))
    print("done")
