# after the values: is the size/slope of the theta row the fixed number of points?
from v2 import *; import math
P=pick()[0]; 
for N in (24,72):
    ph,ct,v,D=one(P,N,.75,'theta'); v0=one(P,N,.75,'vortex')[2]; Ks=[(ct[0]+a,ct[1]-b) for a in (0,3,6) for b in (0,1,2,3)]
    for lab,vv in (('theta',v),('none',v0)):
        res={}
        for n in (12,24,36,48):
            e=(0,)
            for K in Ks:
                if not ph.meets(*K): continue
                xm,ym=K[0]+.5-ph.c[0],K[1]+.5-ph.c[1]
                if abs(xm)>abs(ym): continue
                band=not all(ph.full(K[0]+a,K[1]+b) for a in (-1,0,1) for b in (-1,0,1)); r=[tile.Tile(ph,K,D,vv,s,band).rule(n) for s in ('new','old')]; e=max(e,(epK(r[0],r[1],K),K))
            res[n]=e
        print(N,lab,{n:('%.1e'%e[0],e[1]) for n,e in res.items()},flush=True)
