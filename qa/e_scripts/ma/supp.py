"""post-hoc supplement (report only; added after the validity check of table S failed for all cases): 3-level Richardson (K,2K,4K) with K=128; and per-step transport energy ratio."""
import sys, json
from ma import *
CASES={"main":dict(rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.25),"r1000_m1":dict(rhoB=1000.0,muB=1.0,delta=0.5,alpha0=0.25),
 "r1_m1000":dict(rhoB=1.0,muB=1000.0,delta=0.5,alpha0=0.25),"a0":dict(rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.0),
 "a05":dict(rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.5),"thin":dict(rhoB=1000.0,muB=1000.0,delta=0.125,alpha0=0.25),"ratio1":dict(rhoB=1.0,muB=1.0,delta=0.5,alpha0=0.25)}
name=sys.argv[1]; res=[]
for N in (32,64,128,256):
    cf=Cfg(N,**CASES[name]); ue=cf.vex(cf.nodes,cf.T); K=128
    u1=cf.run(K)[0]; u2=cf.run(2*K)[0]; u4=cf.run(4*K)[0]
    r12=(4*u2-u1)/3; r24=(4*u4-u2)/3; u3=(16*r24-r12)/15
    Eh2=float(np.abs(r24-ue).max()); Eh3=float(np.abs(u3-ue).max()); dd=float(np.abs(r24-r12).max())
    res.append(dict(N=N,Eh2=Eh2,Eh3=Eh3,dd=dd,ok=bool(dd<=0.1*Eh3),floor=1e-10*float(np.abs(ue).max())))
    print(name,res[-1],flush=True)
json.dump(res,open("supp_%s.json"%name,"w"))
