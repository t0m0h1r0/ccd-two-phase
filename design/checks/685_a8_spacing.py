"""研究 #685 (A8)：曲線を 3 組の行の K で運んだ時の、節点の間隔の偏りの増え方。
（以下の前半は 685_kt_lemma.py と同じ基底）(K-t)：曲線の速度の 3 組の行（法線のモーメント・接線の平均・等間隔）で決まる K の、接線の伸びの上限。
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

def march(N,mode,T=1.0,ratio=0.5,shape_name='circle'):
    P,Q,R,Ph,W=basis(N,8); cx,cy=shape(shape_name,N); c=np.r_[cx,cy]
    H=np.hypot(Q @ cx,Q @ cy) @ W/N; tau=ratio*H/1.0; steps=int(np.ceil(T/tau)); tau=T/steps
    dM=Ph-np.roll(Ph,-1,axis=1)
    def vel(x,y,t):   # 滑らかな、引き伸ばしと回転のある流れ（発散 0）
        return np.sin(x)*np.cos(y)+0.5*np.sin(2*y+t), -np.cos(x)*np.sin(y)+0.3*np.cos(x-t)
    def cdot(cp,t):
        a,b=cp[:N],cp[N:]; Xx,Xy=Q @ a,Q @ b; g=np.hypot(Xx,Xy); tx,ty=Xx/g,Xy/g; nx,ny=ty,-tx
        u,v=vel(P @ a,P @ b,t)
        A=np.vstack([np.hstack([(P*(W*g*nx)[:,None]).T @ P,(P*(W*g*ny)[:,None]).T @ P]),
                     np.r_[(W*g*tx) @ P,(W*g*ty) @ P][None,:],
                     np.hstack([(dM*(W*Xx)[:,None]).T @ Q,(dM*(W*Xy)[:,None]).T @ Q])])
        rhs=np.r_[(P*(W*g)[:,None]).T @ (u*nx+v*ny), (W*g) @ (u*tx+v*ty), np.zeros(N)]
        return np.linalg.lstsq(A,rhs,rcond=1e-11)[0]
    def spread(c):
        g=np.hypot(Q @ c[:N],Q @ c[N:]); return g.max()/g.min()-1
    def inv(c):
        g2=(Q @ c[:N])**2+(Q @ c[N:])**2; q=dM.T @ (W*g2); return q
    s0=spread(c); q0=inv(c); prev=None
    for n in range(steps):
        t=(n+0.5)*tau
        if mode=='exact':
            c1=c.copy()
            for it in range(30):
                new=c+tau*cdot((c+c1)/2,t)
                if np.abs(new-c1).max()<1e-14: break
                c1=new
        elif mode=='explicit': c1=c+tau*cdot(c,t)          # X_p=c0（δ=O(τ)）
        else:                                              # 半歩の予測（δ=O(τ²)）
            c1=c+tau*cdot(c+0.5*tau*cdot(c,n*tau),t)
        c=c1
    return steps,tau,s0,spread(c),np.abs(inv(c)-q0).max()/(H**2)
for N in (32,64,128):
    for mode in ('exact','explicit','half'):
        st,tau,s0,s1,d=march(N,mode)
        print(f"Nc={N} {mode:8s} steps={st} tau={tau:.3g}: spread g {s0:.2e} -> {s1:.2e}  drift of (ウ) invariant {d:.2e}",flush=True)
