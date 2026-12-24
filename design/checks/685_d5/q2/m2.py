import numpy as np
from scipy.special import j1
R=.2; gam=1.; T=.5; U0=np.array([.5,.15]); b=np.array([0.,1.]); a=np.array([1.,0.])
def setup(h):
    tau0=h*h; N=int(round(T/tau0)); N+= (N%2==0); tau=T/N; K=int(2.5/tau0)
    k1=2*np.pi*np.arange(0,K+1); k2=2*np.pi*np.arange(-K,K+1)   # half plane
    kx,ky=np.meshgrid(k1,k2,indexing='ij'); kk=np.hypot(kx,ky); kk[0,K]=1
    chi=2*np.pi*R*j1(kk*R)/kk; chi[0,K]=0
    w=np.full(kk.shape,2.); w[0,:]=1.
    return N,tau,K,kx,ky,kk,chi,w
def nrm(f,w,g=1.): return float(np.sqrt(np.sum(w*g*np.abs(f)**2)))
def L(z):   # int_0^1 e^{i z s} ds
    return np.exp(.5j*z)*np.sinc(z/2/np.pi)
def lin(z): # int_0^1 (s-1/2) e^{i z s} ds
    x=z/2; s=np.where(np.abs(x)<1e-3, x/3-x**3/30,(np.sin(x)-x*np.cos(x))/np.where(x==0,1,x)**2)
    return np.exp(1j*x)*.5j*s
res={}
for h in (1/8,1/12,1/16,1/20):
    N,tau,K,kx,ky,kk,chi,w=setup(h); eps=h**4; r={}
    dr=1.-10.
    ku=kx*U0[0]+ky*U0[1]; kb=kx*b[0]+ky*b[1]
    z=ku*tau; q=np.exp(1j*z)
    pref=dr*chi/(-kk**2)
    # step error (time integral over step n), y_n = U+eps*s_n*b, linear interpolation in the step
    def step(s0,s1,ph):
        e=(1j*(ku+eps*s1*kb)*q-1j*(ku+eps*s0*kb))
        sm=(s0+s1)/2; ds=s1-s0
        # (ku+eps*(sm+ds x)kb)^2 = A0 + A1 x + A2 x^2, x in [-1/2,1/2]; A2 term O(eps^2) by midpoint of x^2=1/12
        A=ku+eps*sm*kb
        c=-(tau)*(A*A*L(z)+2*A*eps*ds*kb*lin(z)+(eps*ds*kb)**2/12*L(z))
        return pref*ph*(e-c)
    def run(s,ratio1=False):
        P=np.zeros(kk.shape,complex); ms=0.; ph=np.ones(kk.shape,complex)
        for n in range(N):
            d=step(s(n),s(n+1),ph); P+=d; ms+=tau*nrm(d/tau,w)**2; ph*=q
        return nrm(P,w),np.sqrt(ms)
    e0=eps; 
    eps=0.; r['T0']=run(lambda n:0.)[0]; eps=e0
    r['R1']=run(lambda n:np.cos(n*tau))[0]
    r['R2'],r['R3']=run(lambda n:(-1.)**n)
    # frozen midpoint, capillary part only + convection part, exact velocity
    ph=np.ones(kk.shape,complex); P=np.zeros(kk.shape,complex)
    fro=tau*(np.exp(.5j*z)-L(z))
    for n in range(N): P+=ph*fro; ph*=q
    r['R5']=nrm(P*chi*(gam/R+dr*ku**2/kk**2),w)
    r['M4']=nrm(P*chi*gam/R,w)
    pm=dr*chi*1j*kb/(-kk**2)*L(z)
    for nm,s in (('M1',lambda n:np.cos(n*tau)),('M2',lambda n:(-1.)**n)):
        # sum_n (s_{n+1}-s_n) q^n by Abel-free direct recursion
        S=np.zeros(kk.shape,complex)
        for n in range(N-1,-1,-1): S=S*q+(s(n+1)-s(n))
        r[nm]=nrm(eps*pm*S,w)
    r['M3']=np.sqrt(T)*nrm(eps*2/tau*dr*chi*kb/kk**2,w)
    ka=kx*a[0]+ky*a[1]; sh=np.exp(1j*ka*eps)-1
    r['R6_H-1']=nrm(gam/R*chi*sh,w,1/(1+kk**2))
    d=eps; r['R6_L2']=gam/R*np.sqrt(2*(np.pi*R*R-(2*R*R*np.arccos(d/2/R)-d/2*np.sqrt(4*R*R-d*d))))
    r['R7']=nrm(gam/R*chi*sh*T*L(ku*T),w)
    res[h]=r; print(f"h=1/{round(1/h)} N={N} K={K}",{k:f"{v:.3e}" for k,v in r.items()},flush=True)
hs=sorted(res,reverse=True)
for k in res[hs[0]]:
    print(k,[f"{np.log(res[x][k]/res[y][k])/np.log(x/y):.2f}" for x,y in zip(hs,hs[1:])])
