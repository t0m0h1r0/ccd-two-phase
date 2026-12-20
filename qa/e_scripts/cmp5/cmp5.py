"""E: note 181 sec.11 item 5: steady 1-D variable-viscosity diffusion comparison. Schemes (all CCD-derived or standard, none is plain 2-unknown CCD):
 Kmu (point weights, z-space, A=h^-2 Q^-1 K Q^-1), K0 (BtMfB, exact face resistance), K0+J1 (rhs correction), KG (K0+K0 W_G K0; g-only and full rows)
Setup fixed before running: period 1, h=1/N, mu=1 on xi in (0,1/2), mu=1000 on xi in (1/2,1), xi=x-x1, interface1 at x=alpha*h (face 0), interface2 at face N/2.
Nodal system K u = h^2 f_i (+ corrections), constants removed by bordered solve."""
import numpy as np
MU_A=1.0; MU_B=1000.0
def mu_of(xi):
    y=np.asarray(xi,float)%1.0
    return np.where(y<0.5,MU_A,MU_B)
def Uint(xi):  # int_0^xi dx/mu , affine periodic
    xi=np.asarray(xi,float); k=np.floor(xi); y=xi-k
    per=0.5/MU_A+0.5/MU_B
    v=np.where(y<0.5,y/MU_A,0.5/MU_A+(y-0.5)/MU_B)
    return v+k*per
LAMBDA=0.5/MU_A+0.5/MU_B
class Case:
    def __init__(s,N,alpha=0.25):
        s.N=N;s.h=1.0/N;s.alpha=alpha
        s.x=np.arange(N)*s.h; s.xi=s.x-alpha*s.h          # xi_i=(i-alpha)h
        s.mu_n=mu_of(s.xi)
        # exact face resistance R_k=int dx/mu over face k=[xi_k, xi_k+h]
        a=s.xi; b=s.xi+s.h
        s.R=Uint(b)-Uint(a)                                  # exact (piecewise-linear antiderivative)
        s.mf=s.h/s.R                                         # harmonic-mean face viscosity
        s.xif=s.xi+s.h/2                                     # face centres
    def B(s):
        N=s.N;B=np.zeros((N,N))
        for k in range(N): B[k,k]=-1;B[k,(k+1)%N]=1
        return B
    def K0(s):
        B=s.B(); return B.T @ np.diag(s.mf) @ B
    def J1face(s):
        """J1_k = int_{-h/2}^{h/2} x/mu dx over face k (x from face centre), by exact breakpoints"""
        out=np.zeros(s.N)
        for k in range(s.N):
            lo=s.xi[k]; hi=lo+s.h; c=s.xif[k]
            pts=[lo,hi]+[p for p in np.arange(np.floor(lo)-1,np.floor(hi)+2.5,0.5) if lo<p<hi]
            pts=sorted(pts); v=0.0
            for p,q in zip(pts[:-1],pts[1:]):
                mu=float(mu_of(0.5*(p+q)))
                v+=((q-c)**2-(p-c)**2)/2/mu
            out[k]=v
        return out
def ring_ops(N):
    I=np.eye(N);S=np.roll(I,1,axis=1);Si=S.T   # (S u)_i=u_{i+1}
    C=(S+Si)/2;D=(S-Si)/2
    Q=(2*C @ C+20*C+23*I)/45;P=D @ (C+4*I)/5
    S4=np.sqrt(15)*(S-2*I+Si) @ (S-2*I+Si)/180
    W=(4*C+11*I) @ np.linalg.inv(4*(2*C @ C+20*C+23*I))
    return dict(I=I,C=C,Q=Q,P=P,S4=S4,W=W)
def WGamma(cs,ops):
    m=cs.mf; N=cs.N
    d=np.array([1.0/max(m[(i-1)%N],m[i]) for i in range(N)])
    return ops['W']*np.minimum.outer(d,d)
def exact(cs,test):
    xi=cs.xi; mu=cs.mu_n
    if test==1:
        u=Uint(xi)-LAMBDA*cs.x          # periodic part (u=Uint(xi) with sigma=1 ; Uint(xi) at x: affine slope LAMBDA)
        f=np.zeros(cs.N); fface=np.zeros(cs.N)
    elif test==2:
        u=np.sin(4*np.pi*xi)/(4*np.pi*mu); f=4*np.pi*np.sin(4*np.pi*xi); fface=4*np.pi*np.sin(4*np.pi*cs.xif)
    else:
        u=(1-np.cos(4*np.pi*xi)+np.sin(4*np.pi*xi))/(4*np.pi*mu)
        fx=lambda t: -4*np.pi*np.cos(4*np.pi*t)+4*np.pi*np.sin(4*np.pi*t)
        f=fx(xi); fface=fx(cs.xif)
    return u,f,fface
def operators(cs):
    """returns dict name -> (Kmat, rhs_fn(test)->rhs vector) with system K u = rhs ; rhs includes h^2 f and corrections / affine terms"""
    N,h=cs.N,cs.h; ops=ring_ops(N); K0=cs.K0(); B=cs.B()
    a=LAMBDA*h*(B.T @ cs.mf)                      # K0 applied to affine part Lambda*x
    WG=WGamma(cs,ops); KG=K0+K0 @ WG @ K0; aG=a+K0 @ WG @ a
    Wm=np.diag(cs.mu_n); Kmu=ops['P'].T @ Wm @ ops['P']+ops['S4'].T @ Wm @ ops['S4']
    Qi=np.linalg.inv(ops['Q']); Kmu_s=Qi @ Kmu @ Qi          # = h^2 A_mu
    aMu=Qi @ (LAMBDA*h*(ops['P'].T @ Wm @ np.ones(N)))
    J1=cs.J1face(); 
    def corrJ(fface):
        t=cs.mf*J1*fface     # m_f J1 f_f per face k (between node k,k+1)
        return t-np.roll(t,1)   # node i: face i (right) minus face i-1 (left)
    def rhs_std(test,aff):
        u,f,ff=exact(cs,test); r=h*h*f
        if test==1: r=r-aff
        return r
    d={}
    d['Kmu']=(Kmu_s,lambda t:rhs_std(t,aMu))
    d['K0']=(K0,lambda t:rhs_std(t,a))
    d['K0+J1']=(K0,lambda t:rhs_std(t,a)+corrJ(exact(cs,t)[2]))
    d['KG_g']=(KG,lambda t:rhs_std(t,a))
    d['KG_full']=(KG,lambda t:rhs_std(t,aG))
    return d
def solve_bordered(K,rhs):
    N=K.shape[0]; A=np.zeros((N+1,N+1)); A[:N,:N]=K; A[:N,N]=1; A[N,:N]=1
    sol=np.linalg.solve(A,np.concatenate([rhs,[0.0]])); return sol[:N],sol[N]
def evaluate(cs,name,K,rhsf,test):
    u,f,ff=exact(cs,test); rhs=rhsf(test)
    r=(K @ u-rhs)/cs.h**2
    near=np.zeros(cs.N,bool)
    for c in (0,1,cs.N//2,cs.N//2+1):
        for k in range(-3,4): near[(c+k)%cs.N]=True
    uh,lam=solve_bordered(K,rhs)
    e=(uh-uh.mean())-(u-u.mean())
    return dict(err=float(np.abs(e).max()),err_rel=float(np.abs(e).max()/np.abs(u-u.mean()).max()),res_near=float(np.abs(r[near]).max()),res_far=float(np.abs(r[~near]).max()),lam=float(abs(lam)),rhs_sum=float(abs(rhs.sum())))
def slopes(vals):
    return [float(np.log2(vals[i]/vals[i+1])) if vals[i+1]>0 and vals[i]>0 else float('nan') for i in range(len(vals)-1)]
