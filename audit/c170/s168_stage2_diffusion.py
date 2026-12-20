# 順 1（段 2 の残り）：可変係数の拡散 ρ u_t=(μ u_x)_x（周期・2 つの界面・ρ,μ は相ごとに定数・u と μu_x は連続）の CCD ＋ 跳びの補正 C_Γ の半離散の作用素 R（u̇=R u）。
# 方式：CCD（ライブラリの内部の 2 行・係数そのまま・補正は右辺だけ）。比べの模型ではない。跳びは Ĵ₁・Ĵ₂ まで補正（Ĵ₃ 以上は未補正＝打ち切り：局所の誤差の次数はこのせいで下がる）。
# (a) λ の閉じ方：Ĵ₁=hλ・λ=kLu/(1+kLg)・Ĵ₂=h²Δ U̇（Δ=ρ⁺/μ⁺−ρ⁻/μ⁻・U̇=I_s u̇）・u̇ は陰に解く：(diagρ − Σ μ∘a₂Δ ω^T) u̇ = (μ/h²)∘(S₂ + Σ h a₁ κ ℓ^T) u
# (b) w=μ(u−U) の変換：U=I_s(μu)/I_s(μ)・w は C¹（Ĵ₀=Ĵ₁=0）・Ĵ₂=h²[ρ]U̇・U̇=κ^T u̇：(diagρ − Σ a₂[ρ]κ^T) u̇ = (1/h²) S₂ P u
import numpy as np, sys
sys.path.insert(0,'.')
from s165_known_jump import C_direct_window
from s167_stage2_lower_bound import Lg as Lg_window, hermite5_deriv_at
def lagr6(N,k,theta):
    # 節点 k−2..k+3 の 6 点のラグランジュ補間の重み（s=(k+θ)h）
    idx=np.arange(k-2,k+4); x=idx.astype(float); s=k+theta; w=np.zeros(len(idx))
    for a in range(6):
        w[a]=np.prod([(s-x[b])/(x[a]-x[b]) for b in range(6) if b!=a])
    return idx%N,w
def build_AB(N):
    A=np.zeros((2*N,2*N));B=np.zeros((2*N,N))
    for j in range(N):
        jm,jp=(j-1)%N,(j+1)%N
        A[2*j,2*j]+=1;A[2*j,2*jm]+=7/16;A[2*j,2*jp]+=7/16;A[2*j,2*jm+1]+=1/16;A[2*j,2*jp+1]-=1/16;B[2*j,jp]-=15/16;B[2*j,jm]+=15/16
        A[2*j+1,2*j+1]+=1;A[2*j+1,2*jm+1]-=1/8;A[2*j+1,2*jp+1]-=1/8;A[2*j+1,2*jm]-=9/8;A[2*j+1,2*jp]+=9/8;B[2*j+1,jm]-=3;B[2*j+1,jp]-=3;B[2*j+1,j]+=6
    return A,B
def operators(N,k1,th1,k2,th2,rB,mB,form):
    h=1/N; A,B=build_AB(N); Ainv=np.linalg.inv(A); Z=-np.dot(Ainv,B)
    xs=np.arange(N)*h; s1=(k1+th1)*h; s2=(k2+th2)*h
    heavy=(xs>=s1-1e-15)&(xs<s2-1e-15)
    rho=np.where(heavy,rB,1.0); mu=np.where(heavy,mB,1.0)
    ifs=[(k1,th1,1.0,mB,1.0,rB),(k2,th2,mB,1.0,rB,1.0)]        # (k,θ,μ⁻,μ⁺,ρ⁻,ρ⁺)
    S2=Z[1::2]              # z² の行（N×N）
    a1=[];a2=[];kap=[];ell=[];dlt=[];drho=[];om=[]
    plain1=Z[0::2]; plain2=Z[1::2]
    for (kk,th,mm,mp,rm,rp) in ifs:
        cv=[]
        for m in (1,2):
            Jh=np.zeros(6);Jh[m]=1; js,R1,R2=C_direct_window(N,kk,th,Jh)
            c=np.zeros(2*N)
            for i,j in enumerate(js):
                if 1<=i<=6: c[2*(j%N)]+=R1[i]; c[2*(j%N)+1]+=R2[i]
            cv.append(np.dot(Ainv,c)[1::2])                    # z² への寄与
        a1.append(cv[0]);a2.append(cv[1])
        kk_=mm/mp-1; t=Lg_window(th); kap.append(kk_/(1+kk_*t))
        # ℓ：plain な CCD の jets からエルミートで s の微分（節点 kk・kk+1）
        l=np.zeros(N)
        for q in range(N):
            e=np.zeros(N);e[q]=1; z1=np.dot(plain1,e); z2=np.dot(plain2,e)
            u0=e[kk%N];u1=e[(kk+1)%N]
            l[q]=hermite5_deriv_at(0.0,h,u0,z1[kk%N]/h,z2[kk%N]/h**2,u1,z1[(kk+1)%N]/h,z2[(kk+1)%N]/h**2,th*h)
        ell.append(l)
        dlt.append(rp/mp-rm/mm); drho.append(rp-rm)
        idx,w=lagr6(N,kk,th); o=np.zeros(N); o[idx]=w; om.append(o)
    nI=len(ifs)
    if form=='a':
        M=np.diag(rho).astype(float); K=np.zeros((N,N))
        K+=np.diag(mu/h**2).dot(S2)
        for i in range(nI):
            K+=np.outer(mu/h**2*h*a1[i]*kap[i],ell[i])
            M-=np.outer(mu*a2[i]*dlt[i],om[i])
    else:
        M=np.diag(rho).astype(float)
        kapb=[]
        for i,(kk,th,mm,mp,rm,rp) in enumerate(ifs):
            idx,w=lagr6(N,kk,th); o=np.zeros(N); o[idx]=w
            Imu=np.dot(o,mu); kb=mu*o/Imu              # U=I_s(μu)/I_s(μ)=kb^T u
            kapb.append(kb)
            # w=μ(u−U)：界面ごとの U を使う（界面 1 の近くは U1・界面 2 の近くは U2）：節点を近い界面に割り当てる
        # 全体の関数 w = μu − U₁[μ]₁ H₁ − U₂[μ]₂ H₂（H_i＝x∈[s_i, c_i)：c₁∈(s₁,s₂)・c₂∈(s₂,s₁+1) の切れ目）。界面では C¹（[μu_x]=0）。切れ目では w が既知の値の分だけ跳ぶ（Ĵ₀=U₁[μ]₁ at c₁・U₂[μ]₂ at c₂・高階は 0）→ C_Γ で補正
        xc1=(np.floor(0.5*(s1+s2)/h)+0.5)*h; xc2=(np.floor(0.5*(s2+s1+1)/h)+0.5)*h
        def inreg(a_,b_): return ((xs>=a_-1e-15)&(xs<b_-1e-15))|((xs+1>=a_-1e-15)&(xs+1<b_-1e-15))
        H1=inreg(s1,xc1).astype(float); H2=inreg(s2,xc2).astype(float)
        mus=[ifs[0][3]-ifs[0][2],ifs[1][3]-ifs[1][2]]          # [μ]_i = μ⁺−μ⁻
        P=np.diag(mu).astype(float)
        for i,Hs in enumerate((H1,H2)): P-=mus[i]*np.outer(Hs,kapb[i])
        K=np.dot(S2,P)/h**2
        # 切れ目の Ĵ₀ 補正（z² への寄与）：c1 での Ĵ₀=U₁[μ]₁・c2 での Ĵ₀=U₂[μ]₂
        for i,xc in enumerate((xc1,xc2)):
            kc=int(np.floor(xc/h+1e-9))%N; Jh=np.zeros(6);Jh[0]=1; js,R1,R2=C_direct_window(N,kc,0.5,Jh)
            c=np.zeros(2*N)
            for ii,j in enumerate(js):
                if 1<=ii<=6: c[2*(j%N)]+=R1[ii]; c[2*(j%N)+1]+=R2[ii]
            K+=np.outer(np.dot(Ainv,c)[1::2]*mus[i],kapb[i])/h**2
        for i in range(nI): M-=np.outer(a2[i]*drho[i],kapb[i])
    return M,K,rho,mu
if __name__=='__main__':
    N=32;h=1/N;k1=8;k2=24
    # 既知の答え：界面なし（ρ=μ=1）：R=CCD の 2 階の作用素の固有値の最大（最小の |λ|）が −(2π)²=−39.478
    for f in ('a','b'):
        M,K,rho,mu=operators(N,k1,0.4,k2,0.6,1.0,1.0,f); R=np.linalg.solve(M,K); ev=np.linalg.eigvals(R)
        print("既知（界面なし・形 %s）：最小の |λ|=%.4f（−(2π)²=−39.4784）・max Re=%.2e・定数での R1 の最大 %.1e"%(f,np.sort(np.abs(ev))[1],ev.real.max(),np.abs(np.dot(R,np.ones(N))).max()))
