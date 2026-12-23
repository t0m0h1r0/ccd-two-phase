"""研究 #685 B 7981089357 の問い 1（C の独立の答え）：滑らかな ψ の節点の補間の残り g=curl(ψ−Πψ) と、頂点の双 1 次の流れ関数の回転 v=curl χ の、
対称の内点法の形の値。g は C¹ なので形は Σ_面∫Δη [∂_nχ]。sup_χ |a(g,v)| / ‖v‖_DG（‖Dv‖² ×2 ＋ 4/h ‖[v]‖²）を全ての χ で取る。周期の正方形。
S＝CCD（節点の値の 2 行＋区分 5 次）と C⁴ の 5 次の周期スプライン（節点の補間）の 2 つ。"""
import numpy as np
V=np.array([[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,2,0,0,0],[1,1,1,1,1,1],[0,1,2,3,4,5],[0,0,2,6,12,20]],float); Ci=np.linalg.inv(V)
mono=lambda t,d: np.array([np.prod([j-r for r in range(d)])*t**max(j-d,0) if j>=d else 0*t for j in range(6)]).T
def interp(kind,N,t,d):
    """区間ごとの局所の点 t での d 階微分（点 (cell,q) × 節点の値）"""
    h=1.0/N; I=np.eye(N); Sp=np.roll(I,1,axis=1); Sm=Sp.T
    out=np.zeros((N,len(t),N))
    if kind=='ccd':
        A=np.block([[7/16*(Sp+Sm)+I,-(Sp-Sm)/16],[9/8*(Sp-Sm),I-(Sp+Sm)/8]]); X=np.linalg.solve(A,np.vstack([15/16*(Sp-Sm),3*(Sp-2*I+Sm)])); J=(I,X[:N],X[N:])
        for c in range(N):
            L=np.array([J[0][c],J[1][c],J[2][c],J[0][(c+1)%N],J[1][(c+1)%N],J[2][(c+1)%N]]); out[c]=mono(t,d) @ Ci @ L / h**d
    else:
        def B5(x):  # 中心の 5 次の B スプライン（節点の間隔 1）の d 階
            from math import comb,factorial
            return sum((-1)**k*comb(6,k)*np.where(x+3-k>0,(x+3-k),0.0)**(5-d) for k in range(7))/factorial(5-d)
        M=np.zeros((N,N))
        for i in range(N):
            for j in (-2,-1,0,1,2):
                saved=d
                from math import comb,factorial
                M[i,(i+j)%N]+=sum((-1)**k*comb(6,k)*max(-j+3-k,0)**5 for k in range(7))/120
        Mi=np.linalg.inv(M)
        for c in range(N):
            E=np.zeros((len(t),N))
            for j in range(-2,4):
                E[:,(c+j)%N]+=np.where(np.abs(t-j)<3,B5(t-j),0.0)
            out[c]=E @ Mi / h**d
    return out.reshape(N*len(t),N)
P2=2*np.pi
def psi(x,y,a,b):   # a,b 階の偏微分
    def s(k,x,y,px,py,ph):   # sin(2π(kx x+ky y)+ph)
        return (P2*px)**a*(P2*py)**b*np.sin(P2*(px*x+py*y)+ph+(a+b)*np.pi/2)
    return s(0,x,y,1,2,0.3)+s(0,x,y,1,-1,1.1)+0.5*s(0,x,y,2,1,0.0)
def run(kind,N,pen=4.0):
    h=1.0/N; g,w=np.polynomial.legendre.leggauss(8); t=(g+1)/2; w=w/2
    Iq={d:interp(kind,N,t,d) for d in (0,2)}; I0={d:interp(kind,N,np.array([0.0]),d) for d in (0,2)}
    xn=np.arange(N)*h; F=psi(xn[:,None],xn[None,:],0,0)
    yq=(xn[:,None]+t[None,:]*h).ravel(); wq=np.tile(w*h,N)
    # x の面（x=x_j）の上の Δη(x_j,y_q)、y の面も同様
    DX=psi(xn[:,None],yq[None,:],2,0)+psi(xn[:,None],yq[None,:],0,2)-(I0[2] @ F @ Iq[0].T+I0[0] @ F @ Iq[2].T)
    DY=psi(yq[:,None],xn[None,:],2,0)+psi(yq[:,None],xn[None,:],0,2)-(Iq[2] @ F @ I0[0].T+Iq[0] @ F @ I0[2].T)
    hat=np.zeros((N*len(t),N))
    for c in range(N):
        hat[c*len(t):(c+1)*len(t),c]=1-t; hat[c*len(t):(c+1)*len(t),(c+1)%N]=t
    I=np.eye(N); D2=(np.roll(I,1,axis=1)+np.roll(I,-1,axis=1)-2*I)/h          # [χ_x]_j = Σ D2[j,i] χ_i
    # a(g,v)=Σ_面∫Δη [∂_nχ]
    f=(D2.T @ (DX*wq[None,:]) @ hat)+((hat.T*wq) @ DY @ D2)
    # ノルム：1 次元の行列の積。v=(∂yχ,−∂xχ)
    M=(hat.T*wq) @ hat
    dh=np.zeros((N*len(t),N))
    for c in range(N): dh[c*len(t):(c+1)*len(t),c]=-1/h; dh[c*len(t):(c+1)*len(t),(c+1)%N]=1/h
    K=(dh.T*wq) @ dh; J=D2.T @ D2
    # ‖∇v‖²（相の中のセル）= 2|χ_xy|² + |χ_xx|²(=0) + |χ_yy|²(=0) 、対称勾配 2|Dv|² = 4|χ_xy|²（交差の項 (χ_yy−χ_xx)=0）
    G=4*np.kron(K,K)+pen/h*(np.kron(J,M)+np.kron(M,J))
    fv=f.reshape(-1)
    ew,ev=np.linalg.eigh(G); k=ew>1e-10*ew[-1]; z=ev[:,k].T @ fv
    return np.sqrt(np.sum(z**2/ew[k])), np.abs(DX).max(), np.abs(DY).max()
if __name__=="__main__":
    for kind in ('ccd','spline'):
        prev=None
        for N in (8,12,16,24,32,48):
            s,dx,dy=run(kind,N)
            line=f"{kind:6s} N={N}: sup {s:.3e}  |Δη| on faces {dx:.2e}"
            if prev: q=np.log(N/prev[0]); line+=f"  slopes {np.log(prev[1]/s)/q:.2f} {np.log(prev[2]/dx)/q:.2f}"
            print(line,flush=True); prev=(N,s,dx)
