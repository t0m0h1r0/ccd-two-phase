# 例外 (1)(2) の 1 次元の小さい行列（B 7803638159 順 2）。方式：ノート 179 の空間 V_Γ=V_h^CCD⊕span{χ_{Γ,k}}（CCD＝ライブラリの内部の 2 行・係数そのまま／五次エルミート／χ=b−I_hb・b_k=−B_{k+1}(ξ)/(k+1)!）。周期・N 節点・h=1（x∈[0,N)）・2 界面 X,Y・重い相 [X,Y) の密度 r・他は 1。
import numpy as np, sys
from scipy.linalg import eigh
sys.path.insert(0,'.')
from s172_closure_alpha import herm_coef, build_AB
from numpy.polynomial.legendre import leggauss
G8,W8=leggauss(8)
def bern(n,x):
    from math import comb
    B=[1,-0.5,1/6,0,-1/30,0,1/42,0,-1/30]
    return sum(comb(n,k)*B[k]*x**(n-k) for k in range(n+1))
class Space:
    def __init__(self,N):
        self.N=N; A,B=build_AB(N); Z=-np.linalg.solve(A,B); self.D1=Z[0::2]; self.D2=Z[1::2]
        P=np.zeros((3*N,N)); P[0::3]=np.eye(N); P[1::3]=self.D1; P[2::3]=self.D2; self.P=P
        S=np.roll(np.eye(N),1,axis=1); Si=np.roll(np.eye(N),-1,axis=1); self.Q=(24*np.eye(N)+10*(S+Si)+(S @ S+Si @ Si)/2)/45
        self.Cf=np.array([herm_coef(*np.eye(6)[k]) for k in range(6)])      # Φ_k(t)=Σ_p Cf[k,p] t^p
    def psi(self,x):
        """節点の値の基底 ψ_i(x)（長さ N のベクトル）"""
        N=self.N; j=int(np.floor(x))%N; t=x-np.floor(x); jp=(j+1)%N
        Phi=np.array([sum(self.Cf[k,p]*t**p for p in range(6)) for k in range(6)])
        rows=np.vstack([self.P[3*j:3*j+3],self.P[3*jp:3*jp+3]]); return Phi @ rows
    def bfun(self,x,s,k):
        xi=((x-s)/self.N)%1.0; return -bern(k+1,xi)/np.math.factorial(k+1) if False else -bern(k+1,xi)/float(np.prod(range(1,k+2)))
    def chi(self,x,s,k):
        nodes=np.arange(self.N,dtype=float); bn=np.array([self.bfun(xx,s,k) for xx in nodes])
        return self.bfun(x,s,k)-self.psi(x) @ bn
def quad_points(N,X,Y):
    pts=[];wts=[];rhoflag=[]
    for j in range(N):
        cuts=[j,j+1]+[v for v in (X,Y,X+N,Y+N,X-N,Y-N) if j<v<j+1]; cuts=sorted(set(cuts))
        for lo,hi in zip(cuts[:-1],cuts[1:]):
            mid=0.5*(lo+hi); 
            for g,w in zip(G8,W8): pts.append(0.5*(hi-lo)*g+mid); wts.append(0.5*(hi-lo)*w); rhoflag.append(1 if (X<=mid%N<Y) else 0)
    return np.array(pts),np.array(wts),np.array(rhoflag)
def build(N,X,Y,r,m):
    sp=Space(N); pts,wts,hv=quad_points(N,X,Y); rho=np.where(hv==1,r,1.0)
    Psi=np.array([sp.psi(x) for x in pts])                      # (nq,N)
    cols=[]
    for (s,sg) in ((X,1),(Y,2)):
        for k in range(1,m+1):
            c=np.array([sp.chi(x,s,k) for x in pts]); c=c/np.sqrt(np.sum(wts*c*c)); cols.append(c)   # L²(ρ=1) で規格化
    C=np.array(cols).T if cols else np.zeros((len(pts),0))
    V=np.hstack([Psi,C]); M=(V*(wts*rho)[:,None]).T @ V
    # 節点の値の座標の物理の計量：G1=h diag ρ(x_i)・G2=diag(m_i) セルの質量
    xi=np.arange(N,dtype=float); rho_pt=np.where((X<=xi)&(xi<Y),r,1.0); G1=np.diag(rho_pt)
    ov=np.array([max(0.0,min(Y,i+0.5)-max(X,i-0.5)) for i in range(N)]); G2=np.diag(1.0+(r-1)*ov)
    return sp,pts,wts,rho,Psi,C,M,G1,G2,hv
if __name__=='__main__':
    N=32
    cfg=[("一般（X=0.237・Y=0.726）",0.237*N,0.726*N),("格子点一致（X=0.25・Y=0.75）",8.0,24.0),("一致−1e-7h",8.0-1e-7,24.0+1e-7),("一致+1e-7h",8.0+1e-7,24.0-1e-7)]
    for name,X,Y in cfg:
        print("== 配置：%s（N=%d）"%(name,N))
        for m in (0,3):
            for r in (1,10,1e2,1e3,1e4,1e6):
                sp,pts,wts,rho,Psi,C,M,G1,G2,hv=build(N,X,Y,r,m)
                ev=np.linalg.eigvalsh(M); cond=ev.max()/ev.min()
                d=np.sqrt(np.diag(M)); Mj=M/np.outer(d,d); evj=np.linalg.eigvalsh(Mj); condj=evj.max()/evj.min()
                # (c)：節点の値の座標の部分 M_uu と物理の計量（CCD 部分）：M_uu=Ψᵀ…（先頭の N×N）
                Muu=M[:N,:N]; e1=eigh(Muu,G1,eigvals_only=True); e2=eigh(Muu,G2,eigvals_only=True)
                line="m=%d r=%g：cond₂(M)=%.3e・Jacobi 後 %.3e・(c)M_uu vs h·diagρ(x_i)：[%.3f,%.3f] 比 %.2e・vs セルの質量：[%.3f,%.3f] 比 %.2e"%(m,r,cond,condj,e1.min(),e1.max(),e1.max()/e1.min(),e2.min(),e2.max(),e2.max()/e2.min())
                if m>0:
                    Mcc=M[N:,N:]; Mcu=M[N:,:N]; Sch=Muu-Mcu.T @ np.linalg.solve(Mcc,Mcu); e3=eigh(0.5*(Sch+Sch.T),G2,eigvals_only=True); line+="・拡大の Schur（c を最適に取る）vs セルの質量 [%.3e,%.3f] 比 %.2e"%(e3.min(),e3.max(),e3.max()/max(e3.min(),1e-300))
                print("  "+line)
