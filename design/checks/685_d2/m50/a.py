import numpy as np
g,w=np.polynomial.legendre.leggauss(8); g=(g+1)/2; w=w/2
def ccd(N,H):
    I=np.eye(N);P=np.roll(I,1,1);M=np.roll(I,-1,1)
    A=np.block([[I+7/16*(P+M),-H/16*(P-M)],[9/(8*H)*(P-M),I-1/8*(P+M)]])
    B=np.vstack([15/(16*H)*(P-M),3/H**2*(P-2*I+M)])
    S=np.linalg.solve(A,B); return S[:N],S[N:]
def herm(s):
    # 5次エルミート [f0,Hf0',H2f0'',f1,Hf1',H2f1''] と 微分
    c=np.array([[1,0,0,-10,15,-6],[0,1,0,-6,8,-3],[0,0,.5,-1.5,1.5,-.5],[0,0,0,10,-15,6],[0,0,0,-4,7,-3],[0,0,0,.5,-1,.5]],float)
    V=np.vander(s,6,increasing=True); D=np.zeros_like(V); D[:,1:]=V[:,:-1]*np.arange(1,6)
    return V @ c.T, D @ c.T
def basis(N,sg):
    H=2*np.pi/N; D1,D2=ccd(N,H); x=(sg/H)%N; i=np.floor(x+1e-13).astype(int); s=x-i; i%=N; j=(i+1)%N
    h,d=herm(s); I=np.eye(N)
    f=lambda q:q[:,[0]]*I[i]+q[:,[1]]*H*D1[i]+q[:,[2]]*H*H*D2[i]+q[:,[3]]*I[j]+q[:,[4]]*H*D1[j]+q[:,[5]]*H*H*D2[j]
    return f(h),f(d)/H
class C:
    def __init__(s,N,X,shift=.5):
        H=2*np.pi/N; 
        # 半節点で割った則（μ の折れも節点の線に乗る）
        q=((np.arange(2*N)[:,None]+g)/2*H).ravel(); W=np.tile(w*H/2,2*N)
        s.N,s.H,s.q,s.W=N,H,q,W
        P,dP=basis(N,q); mu,_=basis(N,(q-shift*H)%(2*np.pi)); s.P,s.dP=P,dP
        Xp=dP @ X; nJ=np.stack([Xp[:,1],-Xp[:,0]],1); s.Xp,s.nJ=Xp,nJ; sp=np.hypot(*Xp.T); s.sp=sp
        WP=W[:,None]*P
        A=np.hstack([WP.T @ (nJ[:,[k]]*P) for k in(0,1)])
        dm=mu-np.roll(mu,-1,1)
        U=np.hstack([(W[:,None]*dm).T @ (Xp[:,[k]]*dP) for k in(0,1)])
        T=np.hstack([W @ (Xp[:,[k]]*P) for k in(0,1)])[None]
        s.S=np.vstack([A,U[:-1],T]); s.R=np.linalg.inv(s.S)  # 列 0..N-1:(ア) 最後:(イ)
        s.K=np.hstack([s.R[:,:N],s.R[:,-1:]])
        s.gL=np.concatenate([dP.T @ (W*Xp[:,k]/sp) for k in(0,1)])
        s.gA=np.concatenate([WP.T @ nJ[:,k] for k in(0,1)])  # 積率と同じ組
    def mom(s,v): return np.append(s.P.T @ (s.W*(v*s.nJ).sum(1)), s.W @ (v*s.Xp).sum(1))
    def G(s,K):   # ds でなく dσ の密度: a(σ) nJ + b X'
        a=K.T @ s.gL; return a[:-1],a[-1]
    def dens(s,a,b): return (s.P @ a)[:,None]*s.nJ+b*s.Xp
def curve(N,kind):
    t=2*np.pi*np.arange(N)/N
    if kind=='circle': return np.stack([np.cos(t),np.sin(t)],1)
    f=lambda u:np.stack([1.3*np.cos(u)+.1*np.cos(3*u),np.sin(u)+.05*np.sin(2*u)],1)
    u=np.linspace(0,2*np.pi,40001); d=np.gradient(f(u),u,axis=0,edge_order=2)
    # 等弧長（スペクトルに近い細かさの台形）
    d=np.stack([-1.3*np.sin(u)-.3*np.sin(3*u),np.cos(u)+.1*np.cos(2*u)],1)
    sp=np.hypot(*d.T); c=np.concatenate([[0],np.cumsum((sp[1:]+sp[:-1])/2)]); L=c[-1]
    from scipy.interpolate import CubicSpline
    return f(CubicSpline(c,u)(L*np.arange(N)/N))
def cut(c,W):
    N=c.N; K=c.K.copy(); d=np.abs((np.arange(N)[:,None]-np.arange(N)+N//2)%N-N//2)
    M=(d<=W).astype(float); K[:N,:N]*=M; K[N:,:N]*=M; K[:,-1]=0; return K
