"""E: spatial-order-only test: time-independent (in the moving coordinate) manufactured solution v=a0 w2+b0 w3 (a0=b0=1), F=-(a0 tau2'+b0 tau3'); CCD-reconstruction Galerkin (CCD-derived space)."""
import sys, json
from ma import *
CASES={"main":dict(rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.25),"thin":dict(rhoB=1000.0,muB=1000.0,delta=0.125,alpha0=0.25),"ratio1":dict(rhoB=1.0,muB=1.0,delta=0.5,alpha0=0.25)}
out={}
for name,kw in CASES.items():
    for N in (32,64,128,256):
        cf=Cfg(N,steady=True,tiefix=True,**kw); ue=cf.vex(cf.nodes,cf.T); fl=3e-10*np.abs(ue).max(); Es={}
        for K in (16,32,64,128):
            un,c,ints,d=cf.run(K); Es[K]=cf.errors(un,c,ints)['E']
        out["%s_%d"%(name,N)]=dict(E=Es,floor=fl)
        print(name,N,"E",{K:"%.3e"%v for K,v in Es.items()},"E64/E128=%.4f"%(Es[64]/Es[128]),"floor %.1e"%fl,flush=True)
# floor cause: N=256 main/ratio1 K dependence and conditioning
for name in ("main","ratio1"):
    cf=Cfg(256,steady=True,tiefix=True,**CASES[name]); Ek={}
    for K in (64,128,256,512):
        un,c,ints,d=cf.run(K); Ek[K]=cf.errors(un,c,ints)['E']
    ints=cf.ints0; xq,wq=quad(cf.breaks(ints)); P,_=cf.eval(xq,ints); sw=np.sqrt(cf.rho(xq,ints)*wq); R=np.linalg.qr(sw[:,None]*P)[1]
    D=1/np.sqrt((R**2).sum(0)); condR=float(np.linalg.cond(R*D))
    out["floor_%s"%name]=dict(Ek=Ek,condR_scaled=condR); print("floor",name,{K:"%.3e"%v for K,v in Ek.items()},"cond(R col-scaled)=%.2e"%condR,flush=True)
json.dump(out,open("steady_fix_out.json","w"),indent=1,default=str); print("DONE")
