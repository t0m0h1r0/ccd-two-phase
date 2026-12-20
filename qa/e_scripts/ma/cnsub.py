"""E: CN with m sub-steps inside the viscous step (interface frozen at the mid position, source constant: steady problem) -> time error of the viscous step reduced by m^2; independent of K for large m."""
import sys, json
import scipy.linalg as sl
from ma import *
class CfgSub(Cfg):
    msub=1
    def visc(s,c,ints,dt,tmid,src=True):
        xq,wq=quad(s.breaks(ints)); P,dP=s.eval(xq,ints); rho=s.rho(xq,ints); mu=s.mu(xq,ints)
        M=(P*(rho*wq)[:,None]).T @ P; K=(dP*(mu*wq)[:,None]).T @ dP
        f=(P*(wq*s.Fsrc(xq,tmid,ints))[:,None]).sum(0) if src else np.zeros(P.shape[1])
        D=1.0/np.sqrt(np.diag(M)); Ms=M*np.outer(D,D); Ks=K*np.outer(D,D); d=dt/s.msub
        lu=sl.lu_factor(Ms+0.5*d*Ks); R=Ms-0.5*d*Ks; y=c/D; fd=f*D
        for _ in range(s.msub): y=sl.lu_solve(lu,R @ y+d*fd)
        cn=y*D; return cn,0.5*c @ M @ c,0.5*cn @ M @ cn,0.0,0.0
CASE=dict(rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.25)
def mk(N,m):
    cf=CfgSub(N,steady=True,tiefix=True,**CASE); cf.msub=m; return cf
if __name__=="__main__":
    out={}
    for m in (1,16,64):
        for N in (32,64,128,256):
            K=N//2; cf=mk(N,m); E=cf.errors(*cf.run(K)[:3])['E']; out["%d_%d"%(m,N)]=E
            print("m=%d N=%d K=%d E=%.3e"%(m,N,K,E),flush=True)
    json.dump(out,open("cnsub_out.json","w"))
