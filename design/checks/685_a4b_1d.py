"""研究 #685 (A4b)：CCD の節点の補間の残り g=u−(Iψ)' を、区間の上の全ての離散の試しに当てた大きさ（1 次元、速度＝ψ'）。
移流の型 sup|∫g v|/‖v‖、粘性の型 sup|∫g' v'|/‖v'‖。区間の端が格子の点（node）か切れたセルの中（cut）か。周期（端なし）も。"""
import numpy as np
V=np.array([[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,2,0,0,0],[1,1,1,1,1,1],[0,1,2,3,4,5],[0,0,2,6,12,20]],float); Ci=np.linalg.inv(V)
def jets(N):
    I=np.eye(N); Sp=np.roll(I,1,axis=1); Sm=Sp.T
    A=np.block([[7/16*(Sp+Sm)+I, -(Sp-Sm)/16],[9/8*(Sp-Sm), I-(Sp+Sm)/8]])
    X=np.linalg.solve(A,np.vstack([15/16*(Sp-Sm), 3*(Sp-2*I+Sm)])); return I,X[:N],X[N:]
def basis(N,x,d):
    J=jets(N); h=1/N; i=np.floor(x*N).astype(int); t=x*N-i; i%=N
    D=np.array([np.prod([j-r for r in range(d)])*t**max(j-d,0) if j>=d else 0*t for j in range(6)]).T @ Ci/h**d
    out=np.zeros((len(x),N))
    for c in range(N):
        m=i==c; L=np.array([J[0][c],J[1][c],J[2][c],J[0][(c+1)%N],J[1][(c+1)%N],J[2][(c+1)%N]]); out[m]=D[m] @ L
    return out
P2=2*np.pi
psi=[lambda x:np.sin(P2*x+.3)+.3*np.cos(2*P2*x), lambda x:P2*np.cos(P2*x+.3)-.6*P2*np.sin(2*P2*x), lambda x:-P2**2*np.sin(P2*x+.3)-1.2*P2**2*np.cos(2*P2*x)]
def run(N,a,b,free=True):
    h=1/N; g,w=np.polynomial.legendre.leggauss(12)
    br=np.unique(np.r_[a,b,np.arange(N+1)*h]); br=br[(br>=a-1e-14)&(br<=b+1e-14)]
    x=np.concatenate([p+(g+1)*(q-p)/2 for p,q in zip(br[:-1],br[1:]) if q-p>1e-12]); W=np.concatenate([w*(q-p)/2 for p,q in zip(br[:-1],br[1:]) if q-p>1e-12])
    vals=psi[0](np.arange(N)*h); out=[]
    for d in (1,2):
        B=basis(N,x,d); r=psi[d](x)-B @ vals
        f=(B*W[:,None]).T @ r; G=(B*W[:,None]).T @ B
        ew,ev=np.linalg.eigh(G); k=ew>1e-12*ew[-1]; T=ev[:,k]/np.sqrt(ew[k])
        out.append(np.linalg.norm(T.T @ f))
    return out
if __name__=="__main__":
    for label,ab in (("periodic",lambda h:(0.0,1.0)),("ends at nodes",lambda h:(np.floor(.2/h)*h,np.floor(.7/h)*h)),("cut ends",lambda h:(np.floor(.2/h)*h+.37*h,np.floor(.7/h)*h+.62*h))):
        prev=None
        for N in (10,20,40,80):
            h=1/N; L2,H1=run(N,*ab(h))
            s=""
            if prev: s="  slopes %.2f %.2f"%(np.log2(prev[0]/L2),np.log2(prev[1]/H1))
            print(f"{label:14s} N={N}: advective {L2:.2e}  viscous {H1:.2e}{s}",flush=True); prev=(L2,H1)
