import json, sys
from ma import *
CASES={"main":dict(rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.25),"thin":dict(rhoB=1000.0,muB=1000.0,delta=0.125,alpha0=0.25),"ratio1":dict(rhoB=1.0,muB=1.0,delta=0.5,alpha0=0.25)}
FAM={"1/2":lambda N:N//4,"1/4":lambda N:N//2,"1/8":lambda N:N}   # K = N*T/(2*s), T=1/4
name=sys.argv[1]; out={}
for fam,kf in FAM.items():
    for N in (32,64,128,256):
        K=kf(N); cf=Cfg(N,steady=True,tiefix=True,**CASES[name]); ue=cf.vex(cf.nodes,cf.T)
        E=cf.errors(*cf.run(K)[:3])['E']; out["%s_%d"%(fam,N)]=dict(K=K,E=E,floor=3e-10*float(np.abs(ue).max()),shift_h=N*cf.T/(2*K))
        print(name,"s/h=%s N=%d K=%d shift/h=%.4f E=%.3e floor %.1e"%(fam,N,K,N*cf.T/(2*K),E,out["%s_%d"%(fam,N)]['floor']),flush=True)
json.dump(out,open("families_%s.json"%name,"w"),indent=1)
