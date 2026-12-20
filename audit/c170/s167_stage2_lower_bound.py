# 段 2（ノート 176・B）：1 次元の可変係数の拡散の界面の跳び λ=kLu/(1+kLg)：1+kLg の一様な下界。方式：CCD（ライブラリの内部の 2 行・係数そのまま・補正なしの plain な CCD を滑らかな成分 v に当てる）＋五次エルミートで界面 s の微分を評価する L。
# g=(x−s)_+（標本）。L g（界面の微分の評価を傾きの折れの標本 g に当てた値）・k=μ⁻/μ⁺−1∈(−1,∞)（μ⁻/μ⁺ は 1e-3〜1e3）。
import numpy as np, sys
sys.path.insert(0,'.')
from s162_jump_def import fam
def hermite5_deriv_at(x0,x1,u0,d0,e0,u1,d1,e1,xq):
    # 区間 [x0,x1] の五次エルミート補間 p：p(x0)=u0,p'(x0)=d0,p''(x0)=e0（物理の微分）,x1 も同様。p'(xq) を返す
    L=x1-x0; t=xq-x0
    # p(t)=Σ c_k t^k：c0=u0,c1=d0,c2=e0/2・残りの 3 係数は端の条件から
    c0,c1,c2=u0,d0,e0/2
    A=np.array([[L**3,L**4,L**5],[3*L**2,4*L**3,5*L**4],[6*L,12*L**2,20*L**3]])
    b=np.array([u1-(c0+c1*L+c2*L**2), d1-(c1+2*c2*L), e1-2*c2])
    c3,c4,c5=np.linalg.solve(A,b)
    return c1+2*c2*t+3*c3*t**2+4*c4*t**3+5*c5*t**4
def Lg(theta,h=1.0,M=40,k0=0):
    """節点 j=−M..M、s=θh（節点 0 と 1 の間）。g_j=(x_j−s)_+ に plain な CCD（ライブラリの行）を当て、界面の微分 L g を返す。両端は g の厳密な jets"""
    js=np.arange(-M,M+1); x=js*h; s=theta*h; g=np.maximum(x-s,0.0)
    n=len(js); z1=np.where(x>s,h,0.0); z2=np.zeros(n)           # 厳密な片側 jets（両端の境界の値に使う）
    # 内部の節点 1..n−2 の z を未知にして解く
    nin=n-2; A=np.zeros((2*nin,2*nin)); rhs=np.zeros(2*nin)
    def idx(j): return j-1
    for j in range(1,n-1):
        for w in (1,2):
            r=2*idx(j)+w-1
            if w==1: cu=(-15/16,0,15/16); cz1=(7/16,1,7/16); cz2=(1/16,0,-1/16)
            else: cu=(-3,6,-3); cz1=(-9/8,0,9/8); cz2=(-1/8,1,-1/8)
            # 行：Σ(cz1 z1 + cz2 z2)+Σ cu u = 0 の符号は s162 の規約と同じ（r1: z1+...−15/16(u+−u−)）→ u の項は r1: −15/16 u_{j+1}+15/16 u_{j−1}
            for p,jj in enumerate((j-1,j,j+1)):
                coefu=cu[p] if w==2 else (15/16,0,-15/16)[p]*(-1)   # r1: −15/16(u_{j+1}−u_{j−1})：u_{j+1} の係数 −15/16・u_{j−1} は +15/16
                if w==1: coefu=(15/16,0,-15/16)[p]
                a1=cz1[p] if w==2 else (7/16,1,7/16)[p]
                a2=cz2[p] if w==1 else (-1/8,1,-1/8)[p]
                rhs[r]-=coefu*g[jj]
                if 1<=jj<=n-2:
                    A[r,2*idx(jj)]+=a1 if w==1 else cz1[p]; A[r,2*idx(jj)+1]+=a2 if w==2 else cz2[p]
                else:
                    rhs[r]-=(a1 if w==1 else cz1[p])*z1[jj]+(a2 if w==2 else cz2[p])*z2[jj]
    z=np.linalg.solve(A,rhs); Z1=z1.copy(); Z2=z2.copy(); Z1[1:-1]=z[0::2]; Z2[1:-1]=z[1::2]
    j0=int(np.floor(theta))+M  # 節点 0 のインデックス M・節点 1 は M+1（0≤θ<1）
    i0=M; i1=M+1
    d=hermite5_deriv_at(x[i0],x[i1],g[i0],Z1[i0]/h,Z2[i0]/h**2,g[i1],Z1[i1]/h,Z2[i1]/h**2,s)
    return d
if __name__=='__main__':
    # 既知の答え：滑らかな場（線形 g=x−s）の L は 1（境界の jets を線形の厳密値に替えたら）：ここでは g の代わりに傾きの折れの Lg の θ 依存を出す
    ths=np.linspace(0,1,21)
    t=np.array([Lg(th) for th in ths])
    print("Lg(θ)（g=(x−s)_+ に plain な CCD＋エルミートで s の微分を評価・h=1）：")
    print("  "+" ".join("%.2f"%v for v in t))
    print("  min=%.4f max=%.4f"%(t.min(),t.max()))
    # 1+kLg の最小：k=μ⁻/μ⁺−1，μ⁻/μ⁺=ρ∈[1e-3,1e3]
    rr=np.logspace(-3,3,61)
    for name,tt in (("右にランプ（g=(x−s)_+）",t),("左右入れ替え（θ→1−θ・g̃=(x−s)_−=g−(x−s)：Lg̃=Lg−1・k̃=μ⁺/μ⁻−1）",None)):
        if tt is not None:
            D=np.array([[1+(r-1)*v for v in tt] for r in rr]); i=np.unravel_index(np.argmin(D),D.shape)
            print(" %s：min_(r,θ) (1+kLg)=%.4e（μ⁻/μ⁺=%.3g・θ=%.2f）"%(name,D.min(),rr[i[0]],ths[i[1]]))
            Dn=D/np.minimum(rr,1)[:,None]   # 相対：1+kLg の理想値は min(1,μ⁻/μ⁺) 以上
            print("   理想（Lg∈[0,1]）の下界 min(1,μ⁻/μ⁺) に対する比の最小 %.3f"%Dn.min())
        else:
            tl=t-1.0   # g̃ の Lg̃（g̃ は g−(x−s)・L は線形を厳密に保つ）：左のランプの標本は (x−s)_−=−(x−s)_{−} 符号に注意：ここでは g̃=(x−s)_+−(x−s)=(s−x)_+ の微分＝Lg−1
            D=np.array([[1+(1/r-1)*v for v in -tl[::-1]*(-1)] for r in rr]); 
            # 左のランプ h(x)=(s−x)_+ は x を反転した g：θ→1−θ で Lh=−Lg(1−θ) と等しい（反射対称）
            Lh=-t[::-1]; D=np.array([[1+(1/r-1)*v*(-1) for v in Lh] for r in rr])
            i=np.unravel_index(np.argmin(D),D.shape)
            print(" %s：min (1+k̃Lh)=%.4e（μ⁻/μ⁺=%.3g・θ=%.2f）"%(name,D.min(),rr[i[0]],ths[i[1]]))
