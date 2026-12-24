import sys,time; a_=sys.argv[1:]; from v2 import *; import th,tile4
P=pick()[0]; ph=PL[1][1]; ct=PL[1][2]; tot=0
for N in [int(z) for z in a_[0].split(',')]:
    _,_,v,D=one(P,N,.75,'fold1'); M={sd:th.make(ph,v,D,1.,2.,sd) for sd in ('new','old')}
    for K in eval(a_[1]):
        for sd in ('new','old'):
            tile4.reset(); t=time.time(); band=not all(ph.full(K[0]+a,K[1]+b) for a in (-1,0,1) for b in (-1,0,1)); T=tile4.Tile(ph,K,D,v,sd,band,*M[sd][:2]); r=T.rule(N); ref=ph.pts(*K,0.)[2].sum() if not ph.full(*K) else 1.
            print(N,K,sd,'area err %.1e'%(r[2].sum()-ref),{k:(float('%.2g'%q) if isinstance(q,float) else q) for k,q in tile4.STAT.items()},len(r[2]),'%.2fs'%(time.time()-t),flush=True)
