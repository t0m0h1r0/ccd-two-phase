"""研究 #685 (K-t)：曲線の速度の 3 組の行（法線のモーメント・接線の平均・等間隔）で決まる K の、接線の伸びの上限。
S＝CCD の節点値の再構成（周期、μ_m＝φ_m と読む）。全ての法線のモーメントのベクトルに対する sup
‖t̂·∂_s Kv − 平均‖ / (H_c ‖∂_s(Kv·n)‖) を一般固有値で測る。A の道具の写しではない（行は B 7979859716 の記述から作った）。"""
import numpy as np
def jets(N):
    I=np.eye(N); Sp=np.roll(I,1,axis=1); Sm=Sp.T
    A=np.block([[7/16*(Sp+Sm)+I, -(Sp-Sm)/16],[9/8*(Sp-Sm), I-(Sp+Sm)/8]])
    X=np.linalg.solve(A,np.vstack([15/16*(Sp-Sm), 3*(Sp-2*I+Sm)])); return I,X[:N],X[N:]
V=np.array([[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,2,0,0,0],[1,1,1,1,1,1],[0,1,2,3,4,5],[0,0,2,6,12,20]],float); Ci=np.linalg.inv(V)
def basis(N,ng=10):
    """σ∈[0,N) の半区間ごとの Gauss 点。φ, φ', 半ずらしの μ(σ)=φ(σ−½), φ'', 重み"""
    J=jets(N); g,w=np.polynomial.legendre.leggauss(ng)
    t=np.r_[(g+1)/4,(g+1)/4+0.5]; w=np.r_[w,w]/4; m=len(t)
    ev=lambda t,k: np.array([np.prod([j-i for i in range(k)])*t**max(j-k,0) if j>=k else 0*t for j in range(6)]).T @ Ci
    P=np.zeros((N*m,N)); Q=np.zeros((N*m,N)); R=np.zeros((N*m,N)); Ph=np.zeros((N*m,N))
    Ls=[np.array([J[0][c],J[1][c],J[2][c],J[0][(c+1)%N],J[1][(c+1)%N],J[2][(c+1)%N]]) for c in range(N)]
    for c in range(N):
        P[c*m:(c+1)*m]=ev(t,0) @ Ls[c]; Q[c*m:(c+1)*m]=ev(t,1) @ Ls[c]; R[c*m:(c+1)*m]=ev(t,2) @ Ls[c]
        h=m//2
        Ph[c*m:c*m+h]=ev(t[:h]+0.5,0) @ Ls[(c-1)%N]; Ph[c*m+h:(c+1)*m]=ev(t[h:]-0.5,0) @ Ls[c]
    return P,Q,R,Ph,np.tile(w,N)
def shape(name,N):
    th=np.linspace(0,2*np.pi,20001)
    if name=='circle': x,y=np.cos(th),np.sin(th)
    elif name=='ellipse': x,y=1.25*np.cos(th),0.8*np.sin(th)
    else: r=1+0.1*np.cos(3*th); x,y=r*np.cos(th),r*np.sin(th)
    s=np.r_[0,np.cumsum(np.hypot(np.diff(x),np.diff(y)))]; t=np.arange(N)/N*s[-1]
    return np.interp(t,s,x),np.interp(t,s,y)
def run(name,N,da,dc):
    P,Q,R,Ph,W=basis(N); cx,cy=shape(name,N)
    Xx,Xy=Q @ cx,Q @ cy; g=np.hypot(Xx,Xy); tx,ty=Xx/g,Xy/g; nx,ny=ty,-tx
    Ma=Ph if da else P; Mc=Ph if dc else P
    Ra=np.hstack([(Ma*(W*g*nx)[:,None]).T @ P, (Ma*(W*g*ny)[:,None]).T @ P])          # ∮μ ċ·n ds
    Rb=np.r_[(W*g*tx) @ P,(W*g*ty) @ P][None,:]                                       # 接線の平均
    dM=Mc-np.roll(Mc,-1,axis=1)
    Rc=np.hstack([(dM*(W*Xx)[:,None]).T @ Q, (dM*(W*Xy)[:,None]).T @ Q])              # ∮(μ_m−μ_{m+1}) X'·ċ' dσ
    A=np.vstack([Ra,Rb,Rc]); rhs=np.vstack([np.eye(N),np.zeros((N+1,N))])
    U,s,Vt=np.linalg.svd(A,full_matrices=False); rank=(s>1e-10*s[0]).sum()
    K=Vt[:rank].T @ ((U[:,:rank].T @ rhs)/s[:rank,None])
    res=np.abs(A @ K-rhs).max()
    Ax=P @ K[:N]; Ay=P @ K[N:]; Dx=Q @ K[:N]; Dy=Q @ K[N:]
    ds=W*g
    tan=(tx[:,None]*Dx+ty[:,None]*Dy)/g[:,None]; tan=tan-(ds @ tan)/ds.sum()
    X2,Y2=R @ cx,R @ cy; kap=(Xx*Y2-Xy*X2)/g**3          # n=(t_y,−t_x)、dn/ds=κ t
    deta=(nx[:,None]*Dx+ny[:,None]*Dy)/g[:,None] + kap[:,None]*(tx[:,None]*Ax+ty[:,None]*Ay)
    H=ds.sum()/N
    G1=(tan*ds[:,None]).T @ tan; G2=H**2*(deta*ds[:,None]).T @ deta
    ew,ev=np.linalg.eigh(G2); k=ew>1e-12*ew[-1]; T=ev[:,k]/np.sqrt(ew[k])
    sup=np.sqrt(np.linalg.eigvalsh(T.T @ G1 @ T).max())
    # 道具の確かめ：平行移動 v=e_x を再現し、∂_s(ċ·n) = 曲率の項込みで、接線の伸びは 0
    b=(Ma*(W*g*nx)[:,None]).T @ np.ones(len(W)); c=K @ b
    trans=max(np.abs(P @ c[:N]-1).max(),np.abs(P @ c[N:]).max())
    ratios=[]
    for m in (3,N//4,N//2):
        P_,_,_,_,_=basis(N); sig=np.concatenate([c+np.r_[(np.polynomial.legendre.leggauss(10)[0]+1)/4,(np.polynomial.legendre.leggauss(10)[0]+1)/4+0.5] for c in range(N)])
        b=(Ma*(W*g)[:,None]).T @ np.cos(2*np.pi*m*sig/N+0.3); c=K @ b
        t_=tan @ b; nd=((nx[:,None]*Dx+ny[:,None]*Dy)/g[:,None]) @ b
        ratios.append(np.sqrt(ds @ t_**2/(ds @ nd**2)))
    nd=(nx[:,None]*Dx+ny[:,None]*Dy)/g[:,None]; eta=nx[:,None]*Ax+ny[:,None]*Ay
    G0=(eta*ds[:,None]).T @ eta; ew0,ev0=np.linalg.eigh(G0); k0=ew0>1e-12*ew0[-1]; T0=ev0[:,k0]/np.sqrt(ew0[k0])
    sv=np.cumsum(ds)/ds.sum()*2*np.pi
    asym=[]
    for th in (np.ones_like(sv), np.cos(2*sv+0.4)):
        F=(tan*(ds*th)[:,None]).T @ nd; F=(F+F.T)/2
        asym.append(np.abs(np.linalg.eigvalsh(T0.T @ F@T0)).max())
    return sup,2*N-rank,res,trans,ratios,asym

for name in ('circle','ellipse','mode3'):
    for N in (16,32,64,128,256):
        r=run(name,N,0,1); print(name,N,"asym/|eta|^2: theta=1 %.3g  theta=cos2s %.3g"%tuple(r[5]),flush=True)
