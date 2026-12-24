import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import cho_factor,cho_solve
p=4
xg,wg=np.polynomial.legendre.leggauss(8)
def basis(n,th,xq):
    h=1/n; ints=[(k+th)*h for k in range(n)]  # 0<th<1
    ints=np.array([t for t in ints if .15*h<t<1-.15*h])
    kn=[-1.]*(p+1)+[t-1 for t in ints for _ in range(2)]+[0.]*p+[t for t in ints for _ in range(2)]+[1.]*(p+1)
    kn=np.array(kn); m=len(kn)-p-1
    B=BSpline(kn,np.eye(m),p,extrapolate=False); 
    return np.nan_to_num(B(xq))[:,1:-1],np.nan_to_num(B.derivative()(xq))[:,1:-1]
TH=[.25,.5,.8]
def run(n,r,sign,ctl):
    h=1/n;tau=h*h;N=int(round(.25/tau))
    br=sorted(set([-1.,0.,1.]+[s+(k+t)*h for s in(-1,0) for k in range(n) for t in TH]))
    br=np.array(br);xq=np.concatenate([(a+b)/2+(b-a)/2*xg for a,b in zip(br,br[1:])]);wq=np.concatenate([(b-a)/2*wg for a,b in zip(br,br[1:])])
    rho=np.where(xq<0,1.,1/r); s=np.sqrt(wq)
    S=[basis(n,t,xq) for t in TH]
    # G in weighted quadrature values: restrict to span of all derivatives
    M=np.hstack([s[:,None]*d for _,d in S]); U,sv,_=np.linalg.svd(M,full_matrices=False); U=U[:,sv>1e-10*sv[0]]
    Gq=U/s[:,None]
    K={}
    for i,(b,d) in enumerate(S):
        Mr=b.T@((wq*rho)[:,None]*b);A=d.T@(wq[:,None]*d);D=1/np.sqrt(np.diag(Mr))
        K[i]=(b,cho_factor(D[:,None]*Mr*D),D,cho_factor(2/tau*Mr+A),d.T@(wq[:,None]*Gq))
    rng=np.random.default_rng(1);u=np.zeros((len(xq),U.shape[1]));Q=0;L=xq>0
    for k in range(1,N+1):
        i,j=rng.integers(3,size=2);sg=(-1)**k if sign else 1
        b,_,_,ca,g=K[i]; ym=b@cho_solve(ca,2/tau*(b.T@((wq*rho)[:,None]*u))+(0 if ctl else sg*g))
        b,cm,D,_,g=K[j]; rh=b.T@((wq*rho)[:,None]*(2*ym-u))+(sg*tau*g if ctl else 0)
        u=b@(D[:,None]*cho_solve(cm,D[:,None]*rh))
        if k%max(1,N//32)==0 or k<=4: last=np.linalg.norm(s[L,None]*u[L],2); Q=max(Q,last)
    return Q,last
for ctl,sg in((0,1),(0,0),(1,1)):
    for n in ((8,16) if ctl else (8,16,32)):
        print('ctl' if ctl else 'main','alt' if sg else 'const',n,['%.3g/%.3g'%run(n,r,sg,ctl) for r in(1e2,1e4,1e6,1e8)],flush=True)
