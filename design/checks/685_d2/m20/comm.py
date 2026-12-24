import sys; sys.dont_write_bytecode=True
import numpy as np, scipy.linalg as sl
src=open("../m18/inv.py").read().split("\n")
i=[k for k,l in enumerate(src) if l.startswith("def ph")][0]; j=i+1
while src[j].startswith((" ","\t")) or not src[j].strip(): j+=1
sys.path.insert(0,"EXT_A/scratch-ba"); from ba import S1
exec("\n".join(src[i:j]))
def build(n):
    h=2*np.pi/n; g,w=np.polynomial.legendre.leggauss(12)
    x=((np.arange(n)[:,None]+.5+g/2)*h).ravel(); w=np.tile(w*h/2,n)
    P=np.zeros((x.size,n)); D=P.copy()
    for c in range(n):
        t=(x/h-c+n/2)%n-n/2; P[:,c]=ph(t); D[:,c]=ph(t,1)/h
    K=3*n; k=np.arange(1,K+1); F=np.hstack([np.cos(np.outer(x,k)),np.sin(np.outer(x,k))])/np.sqrt(np.pi)
    return h,x,w,P,D,F,np.r_[k,k].astype(float)
def run(n,ct,law,amp,ctl):
    h,x,w,P,D,F,k=build(n); K=len(k)//2; W=w[:,None]
    M=P.T@(W*P); S=D.T@(W*D); a=(amp*np.sin(x) if amp>0 else -amp+0*x)[:,None]
    A=np.linalg.solve(M,P.T@(W*a*D))              # Pi(a d)
    H=np.zeros((2*K,2*K)); FD=np.hstack([-F[:,K:]*k[:K],F[:,:K]*k[:K]])
    # |d| of spline via Fourier
    absD=F@(k[:,None]*(F.T@(W*P))); B=np.linalg.solve(M,P.T@(W*a*absD))
    A2=B if ctl else A
    R=np.linalg.solve(M,P.T@(W*F))                # Pi on velocity
    ev=lambda X: sl.eigh((S@X+X.T@S)/2,S+1e-9*h*np.eye(n)+0*S+ (P.T@w)[:,None]@(P.T@w)[None,:],eigvals_only=True)
    m1=np.abs(ev(A)).max(),np.abs(ev(B)).max()
    tau=ct*h**law
    N=np.diag(k); I=np.eye; nv=2*K
    # unknown (nu,e). nubar=(nu+nu')/2 ; e_m=e-(tau/2) N R^T S nubar
    C=(tau/2)*N@(R.T@S)
    # eta=(tau/2) R (e-e_m)=(tau/2) R C nubar
    L=-tau*R@C-tau*A-tau*(tau/2)*A2@(R@C)         # acts on nubar
    G1=np.linalg.solve(I(n)-L/2,np.hstack([I(n)+L/2,tau*R]))
    nb=np.hstack([(I(n)+G1[:,:n])/2,G1[:,n:]/2])
    em=np.hstack([np.zeros((nv,n)),I(nv)])-C@nb
    G=np.vstack([G1,2*em-np.hstack([np.zeros((nv,n)),I(nv)])])
    E=np.zeros((n+nv,n+nv)); E[:n,:n]=S+(P.T@w)[:,None]@(P.T@w)[None,:]; E[n:,n:]=np.diag(1/k)
    lam=sl.eigh(G.T@E@G,E,eigvals_only=True).max()
    return m1,(np.sqrt(lam)-1)/tau
if __name__=="__main__":
    print("cols: law n | M1(a d) M1(a|d|) | growth/tau: a=.5sin, a=.5const, eta-term a|d|")
    for law,ct in ((2,.5),(1,.5)):
        for n in (16,32,64,96):
            m,g=run(n,ct,law,.5,0); print("tau~h^%d"%law,n,"| %.4f %.4f |"%m,"%.4f %.2e %.4f"%(g,run(n,ct,law,-.5,0)[1],run(n,ct,law,.5,1)[1]),flush=True)
