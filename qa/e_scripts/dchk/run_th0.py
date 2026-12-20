import sys, pickle
from dm import *
mp.mp.dps=60
N=int(sys.argv[1]); rs=[1,10**3,10**6,10**9,10**12]; km=[1,2,4,8]; out={}
for name,m in (("col4",4),("col3",3)):
    o=run_config(N,mp.mpf(0),m,rs,km); out[name]=o
    print(N,"theta=0",name,"dimV",o['dimV'],"dimQ",o['dimQ'],flush=True)
    for r in rs:
        rec=o[str(mp.mpf(r))]
        print("  r=%g closure=%s kernel_k0=%s | "%(r,mp.nstr(rec['closure'],3),rec['kernel_k0'])+" ".join("k%d ratio=%s"%(mm,mp.nstr(rec[mm]['ratio'],5)) for mm in km),flush=True)
pickle.dump(out,open("th0_%d.pkl"%N,"wb"))
