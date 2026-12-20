import json
from ma import *
CASES={"main":dict(rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.25),"thin":dict(rhoB=1000.0,muB=1000.0,delta=0.125,alpha0=0.25),"ratio1":dict(rhoB=1.0,muB=1.0,delta=0.5,alpha0=0.25)}
KS={32:(23,29),64:(47,53),128:(97,101),256:(197,199)}
import sys
name=sys.argv[1]; out={}
for N,(ka,kb) in KS.items():
    cf=Cfg(N,steady=True,tiefix=True,**CASES[name]); ue=cf.vex(cf.nodes,cf.T); fl=3e-10*np.abs(ue).max()
    Ea=cf.errors(*cf.run(ka)[:3])['E']; Eb=cf.errors(*cf.run(kb)[:3])['E']
    out[N]=dict(Ka=ka,Kb=kb,Ea=Ea,Eb=Eb,floor=fl); print(name,N,"K=%d E=%.3e  K=%d E=%.3e  ratio-1=%.3f floor %.1e"%(ka,Ea,kb,Eb,Ea/Eb-1,fl),flush=True)
json.dump(out,open("steady2_%s.json"%name,"w"),indent=1)
