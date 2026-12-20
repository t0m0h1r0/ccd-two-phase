import sys, json
from cnsub import *
m=int(sys.argv[1]); out={}
for N in (32,64,128,256):
    cf=mk(N,m); E=cf.errors(*cf.run(N//2)[:3])['E']; out[N]=E; print("m=%d N=%d K=%d E=%.3e"%(m,N,N//2,E),flush=True)
json.dump(out,open("cnsub_m%d.json"%m,"w"))
