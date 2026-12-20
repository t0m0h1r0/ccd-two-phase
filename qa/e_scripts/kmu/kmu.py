"""E: constant-stress (affine periodic) test of K_mu = P^T W_mu P + S4^T W_mu S4 (note 181 sec.9), physical-node residual.
Scheme under test: CCD-derived operator (z coordinates, u=Qz), NOT plain 2-unknown CCD. L_mu = -(1/h^2) Q^-1 K_mu Q^-1.
Setup (fixed before running): L=1,h=1/N, sigma=1, mu_A=1 outside, mu_B=ratio between interfaces xa=(C1+alpha)h, xb=(C2+alpha)h,
C1=N/4,C2=3N/4 ; exact u'=sigma/mu(x), u(0)=0, affine-periodic u(x+L)=u(x)+dU. W_mu=diag(mu(x_i)) (node sampling).
residual rhat = h*max_i|(L_mu u)_i|/sigma."""
import numpy as np
def ring(N):
    I=np.eye(N); S=np.roll(I,1,axis=1)   # (S u)_i=u_{i+1}
    Si=S.T
    C=(S+Si)/2; D=(S-Si)/2
    Q=(2*C @ C+20*C+23*I)/45; P=D @ (C+4*I)/5; Z=(C-I) @ (19*I+11*C)/15
    S4=np.sqrt(15)*(S-2*I+Si) @ (S-2*I+Si)/180
    return dict(I=I,Q=Q,P=P,Z=Z,S4=S4)
class Prob:
    def __init__(s,N,ratio,alpha=0.25,C1=None,C2=None):
        s.N=N; s.h=1.0/N; s.ratio=ratio; s.alpha=alpha
        s.C1=N//4 if C1 is None else C1; s.C2=3*N//4 if C2 is None else C2
        s.xa=(s.C1+alpha)*s.h; s.xb=(s.C2+alpha)*s.h
        s.muA=1.0; s.muB=float(ratio)
        s.dU=(s.xa+(1-s.xb))/s.muA+(s.xb-s.xa)/s.muB; s.gamma=s.dU/1.0
    def mu_pt(s,x):
        x=np.asarray(x,float)%1.0
        return np.where((x>=s.xa)&(x<s.xb),s.muB,s.muA)
    def ufun(s,x):
        x=np.asarray(x,float); k=np.floor(x); y=x-k
        a,b=s.xa,s.xb
        v=np.where(y<a,y/s.muA,np.where(y<b,a/s.muA+(y-a)/s.muB,a/s.muA+(b-a)/s.muB+(y-b)/s.muA))
        return v+k*s.dU
def Kmu_ring(pr,ops):
    W=np.diag(pr.mu_pt(np.arange(pr.N)*pr.h))
    P,S4=ops['P'],ops['S4']
    return P.T @ W @ P+S4.T @ W @ S4, W
def residual_twist(pr):
    N,h=pr.N,pr.h; ops=ring(N); K,W=Kmu_ring(pr,ops)
    x=np.arange(N)*h; u=pr.ufun(x); ut=u-pr.gamma*x             # periodic part
    zt=np.linalg.solve(ops['Q'],ut)                            # z = zt + gamma*x (Q x = x)
    Kz=K @ zt+pr.gamma*h*(ops['P'].T @ W @ np.ones(N))               # S4 x=0 ; P x = h*gamma*1 (slope in node-index units: P z gives h u')
    r=-np.linalg.solve(ops['Q'],Kz)/h**2
    return r,u
def residual_chain(pr,m=40):
    N,h=pr.N,pr.h; M=N+2*m; idx=np.arange(-m,N+m); x=idx*h; u=pr.ufun(x)
    I=np.eye(M); S=np.roll(I,1,axis=1); Si=S.T
    C=(S+Si)/2; D=(S-Si)/2
    Q=(2*C @ C+20*C+23*I)/45; P=D @ (C+4*I)/5
    S4=np.sqrt(15)*(S-2*I+Si) @ (S-2*I+Si)/180
    for MM in (Q,):
        for rr in (0,1,M-2,M-1): MM[rr,:]=0; MM[rr,rr]=1
    uu=u.copy(); z=np.linalg.solve(Q,uu)
    W=np.diag(pr.mu_pt(x))
    Kz=P.T @ W @ P @ z+S4.T @ W @ S4 @ z
    y=np.linalg.solve(Q,Kz)
    r=-y/h**2
    return r[m:m+N],u[m:m+N]
def rhat(r,pr): return pr.h*np.abs(r).max()
def flux_exact(pr):
    N,h=pr.N,pr.h; i=np.arange(-1,N+1); x=i*h
    u=pr.ufun(x)
    # exact face resistance int dx/mu over [x_i,x_{i+1}] = u(x_{i+1})-u(x_i) is trivially exact for sigma=1 -> use independent integral:
    res=np.empty(N+1)
    for k in range(N+1):
        a,b=x[k],x[k+1]; res[k]=_int_inv_mu(pr,a,b)
    F=(u[1:]-u[:-1])/res           # flux at faces k between node i=k-1 and k
    r=(F[1:]-F[:-1])/h
    return r
def _int_inv_mu(pr,a,b):
    # integrate 1/mu over [a,b] by exact breakpoints (periodic)
    pts=[a,b]
    for k in range(int(np.floor(a))-1,int(np.floor(b))+2):
        for p in (pr.xa+k,pr.xb+k):
            if a<p<b: pts.append(p)
    pts=sorted(pts); s=0.0
    for p,q in zip(pts[:-1],pts[1:]):
        s+=(q-p)/float(pr.mu_pt(0.5*(p+q)))
    return s
