"""研究 #685 I2：格子の空間への射影の残りを一様に平行移動して射影し直した大きさ（周期・1 次元・界面なし）。
S＝CCD の節点値の再構成（区分 5 次の Hermite）、内積は ∫ψ'ψ'（速度の型）。u=sin 2πx。移動 Δ=θh。
比べ：作用素の版 sup_{z∈S} dist(z(·+Δ), S)/‖z‖。CREST の走りではない。"""
import numpy as np
def jets(N):
    I=np.eye(N); Sp=np.roll(I,1,axis=1); Sm=Sp.T
    A=np.block([[7/16*(Sp+Sm)+I, -(Sp-Sm)/16],[9/8*(Sp-Sm), I-(Sp+Sm)/8]])
    X=np.linalg.solve(A,np.vstack([15/16*(Sp-Sm), 3*(Sp-2*I+Sm)])); return I,X[:N],X[N:]
V=np.array([[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,2,0,0,0],[1,1,1,1,1,1],[0,1,2,3,4,5],[0,0,2,6,12,20]],float); Ci=np.linalg.inv(V)
def dbasis(N,x):
    """点 x での φ_j'(x)（点 × N）"""
    J=jets(N); h=1/N; i=np.floor(x*N).astype(int); t=x*N-i; i%=N
    D=np.array([k*t**max(k-1,0) for k in range(6)]).T@Ci/h
    out=np.zeros((len(x),N))
    for c in range(N):
        m=i==c; L=np.array([J[0][c],J[1][c],J[2][c],J[0][(c+1)%N],J[1][(c+1)%N],J[2][(c+1)%N]]); out[m]=D[m]@L
    return out
def run(N,theta):
    h=1/N; D=theta*h
    g,w=np.polynomial.legendre.leggauss(16)
    br=np.unique(np.concatenate([np.arange(N+1)*h,(np.arange(N)*h+D)%1,(np.arange(N)*h-D)%1,[0,1]]))
    x=np.concatenate([a+(g+1)*(b-a)/2 for a,b in zip(br[:-1],br[1:]) if b-a>1e-13]); W=np.concatenate([w*(b-a)/2 for a,b in zip(br[:-1],br[1:]) if b-a>1e-13])
    B=dbasis(N,x); M=(B*W[:,None]).T@B
    ew,ev=np.linalg.eigh(M); k=ew>1e-10*ew[-1]; T=ev[:,k]/np.sqrt(ew[k])          # 定数の ψ を除く
    proj=lambda f: T@(T.T@((B*W[:,None]).T@f))
    du=lambda y: 2*np.pi*np.cos(2*np.pi*y)
    c=proj(du(x)); wx=du(x)-B@c
    cs=proj(du((x-D)%1)-dbasis(N,(x-D)%1)@c)                                        # T w = w(x−Δ)
    a=np.sqrt(W@wx**2); b=np.sqrt(cs@M@cs)
    Bs=dbasis(N,(x+D)%1)@T; G=(Bs*W[:,None]).T@Bs; X=(B@T*W[:,None]).T@Bs
    kap=np.sqrt(max(np.linalg.eigvalsh(G-X.T@X).max(),0))
    return a,b,kap
for theta in (0.3,0.5):
    prev=None
    for N in (8,12,16,24,32):
        a,b,kap=run(N,theta)
        print(f"theta={theta} N={N}: |w| {a:.2e}  |PTw| {b:.2e}  op sup dist {kap:.3f}"+(f"  slopes w {np.log(prev[0]/a)/np.log(N/prev[2]):.2f} PTw {np.log(prev[1]/b)/np.log(N/prev[2]):.2f}" if prev else ""),flush=True)
        prev=(a,b,N)
