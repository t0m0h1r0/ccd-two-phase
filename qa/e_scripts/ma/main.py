from ma import *
import json, time
EPS=2.2e-16
CASES={
 "main":dict(rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.25),
 "r1000_m1":dict(rhoB=1000.0,muB=1.0,delta=0.5,alpha0=0.25),
 "r1_m1000":dict(rhoB=1.0,muB=1000.0,delta=0.5,alpha0=0.25),
 "a0":dict(rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.0),
 "a05":dict(rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.5),
 "thin":dict(rhoB=1000.0,muB=1000.0,delta=0.125,alpha0=0.25),
 "ratio1":dict(rhoB=1.0,muB=1.0,delta=0.5,alpha0=0.25),
}
Ns=(32,64,128,256); out={}
def tableS(name):
    rows=[]
    for N in Ns:
        cf=Cfg(N,**CASES[name]); ue=cf.vex(cf.nodes,cf.T); fl=1e-10*np.abs(ue).max()
        K0=16
        while True:
            u1,c1,i1,d1=cf.run(K0); u2,c2,i2,d2=cf.run(2*K0)
            uref=(4*u2-u1)/3; Eh=float(np.abs(uref-ue).max()); dd=float(np.abs(u1-u2).max())
            if dd<=0.1*Eh or K0>=128: break
            K0*=2
        er=cf.errors(u2,c2,i2)
        rows.append(dict(N=N,K0=K0,Eh=Eh,dd=dd,ok=bool(dd<=0.1*Eh),floor=fl,E_2K=er['E'],S_near=er['S_near'],mom=er['mom'],L2=er['L2'],
                         numdiss=d2['numdiss'],visc=d2['visc'],cnres=d2['cnres']))
        print(name,"N=%d K0=%d Eh=%.3e |u_K0-u_2K0|=%.2e ok=%s E(2K0)=%.3e S_near=%.2e mom=%.1e numdiss=%.2e visc=%.2e"%(N,K0,Eh,dd,rows[-1]['ok'],er['E'],er['S_near'],er['mom'],d2['numdiss'],d2['visc']),flush=True)
    E=[r['Eh'] for r in rows]; fl=[r['floor'] for r in rows]
    sl=[(float(np.log2(E[i]/E[i+1])) if E[i]>=3*fl[i] and E[i+1]>=3*fl[i+1] else None) for i in range(3)]
    return dict(rows=rows,slopes=sl)
def tableT(name,N):
    cf=Cfg(N,**CASES[name]); ue=cf.vex(cf.nodes,cf.T); fl=1e-10*np.abs(ue).max(); U={}
    for K in (8,16,32,64,128,256,512)[:7]:
        un,c,ints,d=cf.run(K); U[K]=(un,cf.errors(un,c,ints)['E'])
        print(name,"N=%d K=%d E=%.3e"%(N,K,U[K][1]),flush=True)
    D={K:float(np.abs(U[K][0]-U[2*K][0]).max()) for K in (8,16,32,64,128,256)}
    ps=[(K,float(np.log2(D[K]/D[2*K])) if D[K]>=3*fl and D[2*K]>=3*fl else None) for K in (16,32,64,128)]
    return dict(E={K:U[K][1] for K in U},D=D,slopes=ps,floor=fl)
for name in CASES:
    out["S_"+name]=tableS(name)
for name,N in (("main",64),("main",256),("thin",64),("thin",256),("r1000_m1",64),("r1_m1000",64)):
    out["T_%s_%d"%(name,N)]=tableT(name,N)
# diagnostics: per-step transport energy ratio, CN residual (M3 free decay) at N=128 K=64 main
cf=Cfg(128); un,c,ints,dg=cf.run(64,mode="M3"); out["diag_M3_N128"]=dict(cnres=dg['cnres'],numdiss=dg['numdiss'],visc=dg['visc'])
print("M3 N128 K64 cnres=%.2e numdiss=%.3e visc=%.3e"%(dg['cnres'],dg['numdiss'],dg['visc']))
# crossing history: error vs time, K=64, N=128 for alpha0 in 0,0.25,0.5
for a0 in (0.0,0.25,0.5):
    cf=Cfg(128,rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=a0); un,c,ints,dg=cf.run(64,hist=64)
    h=[x[1] for x in dg['hist']]; out["hist_a%.2f"%a0]=h; print("hist a0=%.2f"%a0,["%.1e"%x for x in h[::8]])
json.dump(out,open("main_out.json","w"),indent=1,default=str); print("DONE")
