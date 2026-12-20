"""E: static viscous-only Galerkin on V_h^Gamma with the interface FIXED at phase phi (alpha0=phi): -(mu v')' = F, F=-(a0 tau2'+b0 tau3'), exact v=W2+W3 (steady manufactured solution of M-A steady row). tiefix."""
import sys, json
from ma import *
CASES={"main":dict(rhoB=1000.0,muB=1000.0,delta=0.5),"thin":dict(rhoB=1000.0,muB=1000.0,delta=0.125),"ratio1":dict(rhoB=1.0,muB=1.0,delta=0.5)}
def solve(N,phi,case):
    cf=Cfg(N,steady=True,tiefix=True,alpha0=phi,**CASES[case]); ints=cf.ints0
    xq,wq=quad(cf.breaks(ints)); P,dP=cf.eval(xq,ints); mu=cf.mu(xq,ints)
    K=(dP*(mu*wq)[:,None]).T @ dP; f=(P*(wq*cf.Fsrc(xq,0.0,ints))[:,None]).sum(0)
    xn=cf.nodes+1e-12*cf.h; Pn,_=cf.eval(xn,ints); rowc=Pn.mean(0); nd=P.shape[1]
    A=np.zeros((nd+1,nd+1)); A[:nd,:nd]=K; A[:nd,nd]=rowc; A[nd,:nd]=rowc
    c=np.linalg.solve(A,np.concatenate([f,[0.0]]))[:nd]; uh=Pn @ c; ue=cf.vex(cf.nodes,0.0)
    e=(uh-uh.mean())-(ue-ue.mean()); return float(np.abs(e).max()),3e-10*float(np.abs(ue-ue.mean()).max())
if __name__=="__main__":
    case=sys.argv[1]; out={}
    for k in range(8):
        phi=k/8.0
        rows=[solve(N,phi,case) for N in (32,64,128,256)]; E=[r[0] for r in rows]; fl=rows[0][1]
        sl=[(float(np.log2(E[i]/E[i+1])) if E[i]>=fl and E[i+1]>=fl else None) for i in range(3)]
        out[str(phi)]=dict(E=E,floor=fl,slopes=sl)
        print(case,"phi=%.3f"%phi,"E",["%.3e"%x for x in E],"slopes",[None if s is None else round(s,2) for s in sl],"floor %.1e"%fl,flush=True)
    json.dump(out,open("phase_%s.json"%case,"w"),indent=1)
