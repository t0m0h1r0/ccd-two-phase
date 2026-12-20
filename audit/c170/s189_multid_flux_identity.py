# その 165 の 1：多次元の共有の流束の代数の検算。方式：CCD（ライブラリの内部 2 行）の局所基底 φ̃_i=R_hQe_i（1 次元・N 周期）のテンソル積。I_i＝セル i（[x_i−h/2,x_i+h/2)）の指示関数。
# 恒等式：ΠI_l−Πφ_l=Σ_k D_k ∫₀¹Π_{l≠k}A_l dt（A_l=(1−t)φ_l+tI_l・D_k=I_k−φ_k）。2 次元 D_iW_j+W_iD_j・3 次元 D_i(W_jW_k+D_jD_k/12)+…。数値で点ごとに確かめる（r に依らない代数）。
import numpy as np, sys
sys.path.insert(0,'.')
from s172_closure_alpha import herm_coef, build_AB
def basis_1d(N,M=12):
    A,B=build_AB(N); Z=-np.linalg.solve(A,B); D1=Z[0::2]; D2=Z[1::2]
    S=np.roll(np.eye(N),1,axis=1); Si=np.roll(np.eye(N),-1,axis=1)
    Q=(24*np.eye(N)+10*(S+Si)+(S@S+Si@Si)/2)/45
    Psi=np.zeros((3*N,N)); Psi[0::3]=np.eye(N); Psi[1::3]=D1; Psi[2::3]=D2
    # 標本点：各セルを M 等分した中点（x は節点の単位 h=1：セル i＝[i−½,i+½)）
    xs=(np.arange(N*M)+0.5)/M-0.5; phi=np.zeros((N,len(xs))); I=np.zeros((N,len(xs)))
    for n,x in enumerate(xs):
        j=int(np.floor(x))%N; t=x-np.floor(x); jp=(j+1)%N
        cell=int(np.floor(x+0.5))%N; I[cell,n]=1.0
        for i in range(N):
            c=Psi[:,i:i+1]  # 空
        # φ̃_i の jet：Ψ(Qe_i)
    PQ=Psi@Q    # (3N,N)：列 i が φ̃_i の jet
    for n,x in enumerate(xs):
        j=int(np.floor(x))%N; t=x-np.floor(x); jp=(j+1)%N
        for i in range(N):
            d=(PQ[3*j,i],PQ[3*j+1,i],PQ[3*j+2,i],PQ[3*jp,i],PQ[3*jp+1,i],PQ[3*jp+2,i]); cf=herm_coef(*d); phi[i,n]=sum(cf[p]*t**p for p in range(6))
    return xs,phi,I
if __name__=='__main__':
    N=10; M=8; xs,phi,I=basis_1d(N,M)
    print("1 次元：Σφ̃_i−1 の最大 %.1e・ΣI_i−1 の最大 %.1e"%(np.abs(phi.sum(0)-1).max(),np.abs(I.sum(0)-1).max()))
    D=I-phi; W=(I+phi)/2
    # η_{i+½}=−Σ_{j=0..i}D_j（j=0 をカットとする）・支持
    eta=-np.cumsum(D,axis=0)
    sup=[]
    for i in range(N-1):
        nz=np.where(np.abs(eta[i])>1e-13)[0]; sup.append((xs[nz].min(),xs[nz].max()) if len(nz) else None)
    print("η_{i+½} の支持（x の範囲：面は x=i+½）：",[("%.2f"%a,"%.2f"%b) if (a,b) else None for (a,b) in [(s if s else (None,None)) for s in sup[:6]]]," …（i=0 はカットの端）")
    i0=4; nz=np.where(np.abs(eta[i0])>1e-13)[0]; print("  i=%d：支持 x∈[%.2f,%.2f]（面 x=%.1f から左 %.2f・右 %.2f）"%(i0,xs[nz].min(),xs[nz].max(),i0+0.5,i0+0.5-xs[nz].min(),xs[nz].max()-(i0+0.5)))
    # 2 次元：D_iW_j+W_iD_j=I_iI_j−φ_iφ_j（点ごと）
    err2=0
    for i in range(N):
        for j in range(N):
            lhs=np.outer(I[i],I[j])-np.outer(phi[i],phi[j]); rhs=np.outer(D[i],W[j])+np.outer(W[i],D[j]); err2=max(err2,np.abs(lhs-rhs).max())
    print("2 次元：恒等式の最大差 %.1e"%err2)
    # 3 次元：D_i(W_jW_k+D_jD_k/12)+W_i... の対称形：ΠI−Πφ=Σ_k D_k ∫Π_{l≠k}A_l dt（ランダムな点・ランダムな添字）
    rng=np.random.default_rng(0); err3=0
    for it in range(300):
        pts=rng.integers(0,len(xs),3); idx=rng.integers(0,N,3)
        Ia=[I[idx[l],pts[l]] for l in range(3)]; Pa=[phi[idx[l],pts[l]] for l in range(3)]
        lhs=np.prod(Ia)-np.prod(Pa)
        def avg2(a,b,Ia_,Pa_): return Pa_[a]*Pa_[b]/3+(Pa_[a]*Ia_[b]+Ia_[a]*Pa_[b])/6+Ia_[a]*Ia_[b]/3
        rhs=sum((Ia[k]-Pa[k])*avg2(*[l for l in range(3) if l!=k],Ia,Pa) for k in range(3))
        err3=max(err3,abs(lhs-rhs))
    print("3 次元：恒等式の最大差 %.1e（ランダム 300 点）・W_jW_k+D_jD_k/12=∫₀¹A_jA_k dt の確かめ："%err3,end="")
    a=(1.3,0.4,-0.7,2.0); # φ_j,I_j,φ_k,I_k のランダム
    pj,ij,pk,ik=a; Wj=(ij+pj)/2;Wk=(ik+pk)/2;Dj=ij-pj;Dk=ik-pk; print(" 差 %.1e"%abs(Wj*Wk+Dj*Dk/12-(pj*pk/3+(pj*ik+ij*pk)/6+ij*ik/3)))
    # 2 次元の面の流束の共有：δP_{ij}=F^x_{i−½,j}−F^x_{i+½,j}+F^y_{i,j−½}−F^y_{i,j+½}（任意の r で）・F^x_{i+½,j}=∫η^x_{i+½}W_j r（面ごとに 1 つ）
    Nn=8; xs8,ph8,I8=basis_1d(Nn,6); D8=I8-ph8; W8=(I8+ph8)/2; eta8=-np.cumsum(D8,axis=0)
    rng=np.random.default_rng(1); r=rng.normal(size=(len(xs8),len(xs8)))      # 任意の r（直交でなくてよい）
    def Fx(i,j): return np.sum(np.outer(eta8[i],W8[j])*r)          # 面 (i+½,j)
    def Fy(i,j): return np.sum(np.outer(W8[i],eta8[j])*r)
    err=0
    for i in range(1,Nn-1):
        for j in range(1,Nn-1):
            lhs=np.sum((np.outer(I8[i],I8[j])-np.outer(ph8[i],ph8[j]))*r)
            rhs=(Fx(i-1,j)-Fx(i,j))+(Fy(i,j-1)-Fy(i,j)); err=max(err,abs(lhs-rhs))
    print("2 次元の流束の収支（カットの端を除く i,j=1..%d・任意の r）の最大差 %.1e"%(Nn-2,err))
    # 面の共有：セル (i,j) が失う F^x_{i+½,j} と、セル (i+1,j) が得る F^x_{i+½,j} は同じ式（上の rhs で Fx(i,j) が (i,j) に−・(i+1,j) に+）：Σ_{i,j}δP は周期で相殺
    tot=sum(np.sum((np.outer(I8[i],I8[j])-np.outer(ph8[i],ph8[j]))*r) for i in range(Nn) for j in range(Nn))
    print("   Σ_{ij}∫(I_iI_j−φ_iφ_j)r（全セルの和）= %.2e（Σ=ΠΣ−ΠΣ=0）"%tot)
    # --- 局所の核：η^loc_{i+½}(x)=−Σ_{j=i−5}^{i}D_j(x)・支持 [x_{i−2},x_{i+3}] の外は 0（無限の直線の核の周期化）
    Nl=12; xl,phl,Il=basis_1d(Nl,8); Dl=Il-phl
    def etaloc(i):
        e=-sum(Dl[(j)%Nl] for j in range(i-5,i+1))
        mask=((xl>=i-2)&(xl<=i+3))      # 支持＝[x_{i−2},x_{i+3}]（節点の単位）
        return np.where(mask,e,0.0)
    e6=etaloc(6); nz=np.where(np.abs(e6)>1e-13)[0]
    outside=-sum(Dl[j%Nl] for j in range(1,7)); inwin=(xl>=6-2)&(xl<=6+3); outside=np.where(inwin,0.0,outside)[(xl>=6-3)&(xl<=6+4)]   # 窓の両隣のセル（打ち切りの残りは遠い所にだけ出る）
    print("局所の核：i=6 の η^loc の支持 x∈[%.2f,%.2f]（面 x=6.5）・窓の両隣 1 セル（x∈[3,10]）の窓の外の打ち切った和の最大 %.2e（0 であるべき）"%(xl[nz].min(),xl[nz].max(),np.abs(outside).max()))
    dif=max(np.abs(-(etaloc(i)-etaloc(i-1))-Dl[i%Nl]).max() for i in range(3,10))
    print("  −(η^loc_{i+½}−η^loc_{i−½})=D_i の最大差（i=3..9）%.1e"%dif)
    rng=np.random.default_rng(2); r=rng.normal(size=(len(xl),len(xl))); err=0
    for i in range(4,9):
        for j in range(4,9):
            lhs=np.sum((np.outer(Il[i%Nl],Il[j%Nl])-np.outer(phl[i%Nl],phl[j%Nl]))*r)
            Wi=(Il+phl)/2
            Fx=lambda a,b: np.sum(np.outer(etaloc(a),Wi[b%Nl])*r); Fy=lambda a,b: np.sum(np.outer(Wi[a%Nl],etaloc(b))*r)
            rhs=(Fx(i-1,j)-Fx(i,j))+(Fy(i,j-1)-Fy(i,j)); err=max(err,abs(lhs-rhs))
    print("2 次元（局所の核・N=12・i,j=4..8・任意の r）：収支の最大差 %.1e"%err)
