"""E: viscous step with exact exponential time integration (K-independent in time) for frozen interface at the mid position:
 M c' = -K c + f  ->  c(t+dt) = c_p + exp(-dt A)(c - c_p), A=M^-1 K, K c_p = f (non-constant modes). Replaces CN in the Strang step."""
import sys, json
import scipy.linalg as sl
from ma import *
class CfgExp(Cfg):
    def visc(s,c,ints,dt,tmid,src=True):
        xq,wq=quad(s.breaks(ints)); P,dP=s.eval(xq,ints); rho=s.rho(xq,ints); mu=s.mu(xq,ints)
        M=(P*(rho*wq)[:,None]).T @ P; K=(dP*(mu*wq)[:,None]).T @ dP
        f=(P*(wq*s.Fsrc(xq,tmid,ints))[:,None]).sum(0) if src else np.zeros(P.shape[1])
        D=1.0/np.sqrt(np.diag(M)); Ms=M*np.outer(D,D); Ks=K*np.outer(D,D); Ms=(Ms+Ms.T)/2; Ks=(Ks+Ks.T)/2
        lam,X=sl.eigh(Ks,Ms)                    # Ks x = lam Ms x ; X^T Ms X = I   (scaled coords y=c/D)
        y=c/D; a=X.T @ (Ms @ y); fi=X.T @ (f*D)
        tol=1e-9*lam.max(); pos=lam>tol
        ap=np.where(pos,fi/np.where(pos,lam,1.0),0.0)
        an=np.where(pos,ap+np.exp(-lam*dt)*(a-ap),a)         # constant mode (lam~0): unchanged (compatible forcing)
        yn=X @ an; cn=yn*D
        E0=0.5*c @ M @ c; E1=0.5*cn @ M @ cn
        return cn,E0,E1,0.0,0.0
CASE=dict(rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.25)
if __name__=="__main__":
    mode=sys.argv[1]; out={}
    for N in (32,64,128,256):
        K=N//2; cls=CfgExp if mode=="exp" else Cfg
        cf=cls(N,steady=True,tiefix=True,**CASE); E=cf.errors(*cf.run(K)[:3])['E']; out[N]=E
        print(mode,"N=%d K=%d E=%.3e"%(N,K,E),flush=True)
    json.dump(out,open("cnexp_%s.json"%mode,"w"))
