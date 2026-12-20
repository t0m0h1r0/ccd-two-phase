import sys, pickle
from dm2 import *
mp.mp.dps=60
N=int(sys.argv[1]); th=sys.argv[2]; theta=mp.mpf(eval(th))
rs=[1,10**3,10**6,10**9,10**12]; km=[1,2,4,8]
o=run_pw(N,theta,rs,km); print(N,th,"pairPW dimV",o['dimV'],"dimQ",o['dimQ'],flush=True)
for r in rs:
    rec=o[str(mp.mpf(r))]; print("  r=%g closure=%s kernel_k0=%s | "%(r,mp.nstr(rec['closure'],3),rec['kernel_k0'])+" ".join("k%d:%s"%(mm,mp.nstr(rec[mm]['ratio']-1,5)) for mm in km)+" | mu1=%s"%mp.nstr(rec['mu'][0],12),flush=True)
pickle.dump(o,open("pw_%d_%s.pkl"%(N,th.replace('/','_')),"wb"))
