import time; from v2 import *; import th,tile3
P=pick()[0]; ph=PL[1][1]; ct=PL[1][2]
for N in (24,):
    _,_,v,D=one(P,N,.75,'fold1'); M={sd:th.make(ph,v,D,1.,2.,sd) for sd in ('new','old')}
    for K in ((-6,18),(6,18),(-6,19),(6,17)):
        for sd in ('new','old'):
            tile3.STAT.update(pc=0,ab=0.,minJ=1.,drop=0,dropA=0.,cross=0,scale=0.,neg=0); t=time.time(); band=not all(ph.full(K[0]+a,K[1]+b) for a in (-1,0,1) for b in (-1,0,1)); T=tile3.Tile(ph,K,D,v,sd,band,*M[sd][:2]); r=T.rule(N); ref=ph.pts(*K,0.)[2].sum() if not ph.full(*K) else 1.
            print(N,K,sd,'area err %.1e'%(r[2].sum()-ref),{k:(float('%.2g'%q) if isinstance(q,float) else q) for k,q in tile3.STAT.items()},len(r[2]),'%.2fs'%(time.time()-t),flush=True)
