"""E: free decay (F=0), w2-type vs w3-type initial value, time order of CN (Strang) on CCD-reconstruction Galerkin. reference = same-N solution with K=1024."""
import sys, json
from ma import *
out={}
mode=sys.argv[1]; T=float(sys.argv[2])
for N in (64,128,256):
    cf=Cfg(N,T=T,tiefix=True); Us={}
    for K in (16,32,64,128,512,1024):
        Us[K]=cf.run(K,mode=mode)[0]
    v0=np.abs(cf.nodal(cf.init(mode),cf.ints0)).max(); ref=Us[1024]
    e={K:float(np.abs(Us[K]-ref).max()) for K in (16,32,64,128,512)}
    out[N]=dict(e=e,v0=float(v0),vref=float(np.abs(ref).max()),refcheck=float(e[512]/e[128]))
    sl=[float(np.log2(e[K]/e[2*K])) for K in (16,32,64)]
    print(mode,"T=%g"%T,"N=%d"%N,"e",{K:"%.3e"%v for K,v in e.items()},"slopes",["%.3f"%x for x in sl],"e512/e128=%.3f"%(e[512]/e[128]),"|v(T)|max %.2e"%np.abs(ref).max(),flush=True)
json.dump(out,open("freefix_%s_%g.json"%(mode,T),"w"),indent=1)
