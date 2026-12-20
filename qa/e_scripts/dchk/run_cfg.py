import sys, json, pickle
from dm import *
mp.mp.dps=60
N=int(sys.argv[1]); th=sys.argv[2]; theta=mp.mpf(eval(th))   # e.g. 1/4
rs=[1,10**3,10**6,10**9,10**12]; km=[1,2,4,8]
out={}
for name,m in (("pair5",5),("col4",4),("col3",3)):
    out[name]=run_config(N,theta,m,rs,km)
    print(N,th,name,"dimV",out[name]['dimV'],"dimQ",out[name]['dimQ'],flush=True)
    for r in rs:
        rec=out[name][str(mp.mpf(r))]
        print("  r=%g closure=%s kernel_k0=%s | "%(r,mp.nstr(rec['closure'],3),rec['kernel_k0'])+" ".join("k%d:%s"%(mm,mp.nstr(rec[mm]['ratio']-1,5)) for mm in km)+" | mu1=%s"%mp.nstr(rec['mu'][0],12),flush=True)
pickle.dump(out,open("cfg_%d_%s.pkl"%(N,th.replace('/','_')),"wb"))
