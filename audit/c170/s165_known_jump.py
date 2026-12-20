# 段 1（ノート 176・B 7792123674）：既知の跳びの 1 次元の区分多項式を、ライブラリの CCD の係数・一様な格子のまま、右辺の補正 C_Γ だけで厳密に微分できるか。
# 方式：CCD（1 階 z1=h u′ と 2 階 z2=h²u″ の陰な連立・ライブラリの内部の 2 行・係数そのまま）。比べの模型ではない。
# 行：r1: z1_i+7/16(z1_{i+1}+z1_{i-1})+1/16(z2_{i-1}-z2_{i+1})-15/16(u_{i+1}-u_{i-1})=0・r2: z2_i-1/8(z2_{i±1})+9/8(z1_{i+1}-z1_{i-1})-3(u_{i+1}-2u_i+u_{i-1})=0
# 区分多項式：u=p_L(x)（x<s）・p_R(x)（x≥s）・q=p_R−p_L の跳び J_k=q^(k)(s)（k=0..5）。C_Γ＝(厳密な 1 つ側の z・u に当てた行の残差)＝行を H(x−s)q の標本に当てた物（J だけで決まる）。
import numpy as np
from numpy.polynomial import polynomial as Pn
rng=np.random.default_rng(1)
def rows_apply(zs1,zs2,u):          # 周期の配列に行を当てた残差 (r1,r2)
    n=len(u); sh=lambda a,k:np.roll(a,-k)
    r1=zs1+7/16*(sh(zs1,1)+sh(zs1,-1))+1/16*(sh(zs2,-1)-sh(zs2,1))-15/16*(sh(u,1)-sh(u,-1))
    r2=zs2-1/8*(sh(zs2,1)+sh(zs2,-1))+9/8*(sh(zs1,1)-sh(zs1,-1))-3*(sh(u,1)-2*u+sh(u,-1))
    return r1,r2
def piece_data(coefs,x,h):          # 多項式 sum c_k x^k：u・z1=h u′・z2=h² u″
    c=np.array(coefs); return Pn.polyval(x,c),h*Pn.polyval(x,Pn.polyder(c)),h*h*Pn.polyval(x,Pn.polyder(c,2))
def C_formula(N,k,theta,Jhat):      # s=(k+θ)h：右側の節点 j≥k+1（θ=0 なら節点 k は右）の dj=(q,h q′,h² q″)(x_j) を行に当てる
    h=1/N; s=(k+theta)*h; r1=np.zeros(N); r2=np.zeros(N)
    # q の Taylor：q(x)=Σ J_k (x−s)^k/k!，Jhat_k=h^k J_k
    from math import factorial
    qc=np.array([Jhat[m]/h**m/factorial(m) for m in range(6)])   # (x−s) の冪の係数
    right=np.zeros(N,bool); jj=np.arange(N)
    xs=jj*h; right=(xs>=s-1e-15) if True else None
    # 周期なので範囲 k−1..k+2 だけ見ればよい（他の行の残差は 0 になる＝局所性）
    u=np.zeros(N); a1=np.zeros(N); a2=np.zeros(N)
    for j in range(N):
        if right[j] and j>=k-3 and j<=k+4:     # 局所の窓の中の右側
            t=xs[j]-s
            u[j]=Pn.polyval(t,qc); a1[j]=h*Pn.polyval(t,Pn.polyder(qc)); a2[j]=h*h*Pn.polyval(t,Pn.polyder(qc,2))
    # 窓の外（右側の全て）は 1 つの多項式の延長：行は多項式（q）に厳密（次数 5 以下）ので残差 0。窓の外を全て右側とみなし、左端の窓の境界は別に扱う：非周期の窓で計算
    return u,a1,a2,xs,s
def C_direct_window(N,k,theta,Jhat):
    """窓：節点 k−3..k+4 の 8 点・中の行 k−2..k+3 の残差（両端は窓の外を見るので除く）。右の側は q の標本・左は 0"""
    h=1/N; s=(k+theta)*h; from math import factorial
    qc=np.array([Jhat[m]/h**m/factorial(m) for m in range(6)])
    js=np.arange(k-3,k+5); xs=js*h; right=xs>=s-1e-15
    t=xs-s; u=np.where(right,Pn.polyval(t,qc),0.0)
    a1=np.where(right,h*Pn.polyval(t,Pn.polyder(qc)),0.0); a2=np.where(right,h*h*Pn.polyval(t,Pn.polyder(qc,2)),0.0)
    R1=np.zeros(8);R2=np.zeros(8)
    for i in range(1,7):
        R1[i]=a1[i]+7/16*(a1[i+1]+a1[i-1])+1/16*(a2[i-1]-a2[i+1])-15/16*(u[i+1]-u[i-1])
        R2[i]=a2[i]-1/8*(a2[i+1]+a2[i-1])+9/8*(a1[i+1]-a1[i-1])-3*(u[i+1]-2*u[i]+u[i-1])
    return js,R1,R2
if __name__=='__main__':
    N=32;h=1/N;k=10
    # (0) 既知の答え：1 つの多項式（跳びなし）は、次数 5 まで残差が 0・次数 6 は 0 でない
    x=np.arange(8)*h
    for deg in (5,6,7):
        c=np.zeros(deg+1); c[deg]=1; u,z1,z2=piece_data(c,x,h)
        R1=[z1[i]+7/16*(z1[i+1]+z1[i-1])+1/16*(z2[i-1]-z2[i+1])-15/16*(u[i+1]-u[i-1]) for i in range(1,7)]
        R2=[z2[i]-1/8*(z2[i+1]+z2[i-1])+9/8*(z1[i+1]-z1[i-1])-3*(u[i+1]-2*u[i]+u[i-1]) for i in range(1,7)]
        print("既知：単項式 x^%d の行の残差の最大 %.2e"%(deg,max(np.abs(R1).max(),np.abs(R2).max())))
    # (1) 局所性：補正が出る行（|C|>1e-12）を θ の全区間・各 J_k（単位ベクトル）で数える
    print("(1) 局所性：s=(k+θ)h（θ=0 は節点 k が右側）・Ĵ_m=1（m=0..5）ごとの、補正が 0 でない行（節点番号 j−k・方程式 1/2）：")
    for th in (0.0,0.3,0.999999):
        rows=set()
        for m in range(6):
            Jh=np.zeros(6);Jh[m]=1; js,R1,R2=C_direct_window(N,k,th,Jh)
            for i in range(8):
                if abs(R1[i])>1e-12: rows.add((int(js[i]-k),1))
                if abs(R2[i])>1e-12: rows.add((int(js[i]-k),2))
        print("  θ=%g：%s"%(th,sorted(rows)))
    # (2) 有界：全 θ・Ĵ_m=1 での補正の最大
    print("(2) 有界：max_θ |C|（Ĵ_m=1・θ を 2001 点・θ=0 の側と 1−の側を含む）：")
    for m in range(6):
        Jh=np.zeros(6);Jh[m]=1; mx=0
        for th in np.linspace(0,1-1e-9,2001):
            js,R1,R2=C_direct_window(N,k,th,Jh); mx=max(mx,np.abs(R1).max(),np.abs(R2).max())
        print("  Ĵ_%d=1：max|C|=%.3f"%(m,mx))
    # (3) 節点を通る時の補正の飛び（θ=0 の側と θ=1−の側の差）
    print("(3) s が節点 k+1 を通る時の補正の飛び（θ→1− と、次の区間の θ=0）の最大：")
    for m in range(6):
        Jh=np.zeros(6);Jh[m]=1
        js,Ra1,Ra2=C_direct_window(N,k,1-1e-12,Jh); js2,Rb1,Rb2=C_direct_window(N,k+1,1e-12,Jh)
        # 節点番号で揃える
        d=0
        for i,j in enumerate(js):
            if j in js2:
                ii=list(js2).index(j); d=max(d,abs(Ra1[i]-Rb1[ii]),abs(Ra2[i]-Rb2[ii]))
        print("  Ĵ_%d=1：飛び %.3f"%(m,d))
    # (4) 流束の形（命題 ε-7）：補正が F_{k+½}（面 k〜k+1 の 1 つの量）として両側の行に ±で入るか：C_{k+1}=−C_k（方程式 1・2 ごと）
    print("(4) 流束の形の検査（θ=0.3）：Ĵ_m=1 ごとに (C1_k, C1_{k+1}, C2_k, C2_{k+1})（k 番目の行は節点 k）：")
    for m in range(6):
        Jh=np.zeros(6);Jh[m]=1; js,R1,R2=C_direct_window(N,k,0.3,Jh); a=list(js).index(k); b=list(js).index(k+1)
        print("  Ĵ_%d：%+.4f %+.4f %+.4f %+.4f"%(m,R1[a],R1[b],R2[a],R2[b]))
    print("(4b) 両側の行の和 C_k+C_{k+1}（共有 1 流束なら 0）：θ=0.0/0.3/0.7/0.999 の 方程式 1・2")
    for m in range(6):
        Jh=np.zeros(6);Jh[m]=1; out=[]
        for th in (0.0,0.3,0.7,0.999):
            js,R1,R2=C_direct_window(N,k,th,Jh); out.append("%+.3f/%+.3f"%(R1[1:7].sum(),R2[1:7].sum()))
        print("  Ĵ_%d：%s"%(m,"  ".join(out)))
