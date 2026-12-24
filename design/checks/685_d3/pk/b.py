from t import *
import time
rng=np.random.default_rng(5)
s=Sp(Ph((.3,.2),6.3,True)); print('n outer checked',sum(not s.inner((K[0]+a-2,K[1]+b-2)) for K in cuts(s.ph) for a in range(6) for b in range(6)))
def centers(r):
    c=[tuple(rng.random(2)) for _ in range(3)]
    sag=r-(r*r-.25)**.5
    for e in (.01,.5):
        for cx in (.5,0.): c.append((cx,np.ceil(r)+e-r))
    c.append((.5,np.ceil(r)+sag+.001-r))   # lone full cell at the apex row
    c.append((.5,np.ceil(r)+sag-.001-r))
    return c
t0=time.time()
for inn in (True,False):
    for r in (1.45,2.,2.9,4.,8.,20.,50.):
        out={}
        for d in (3,5):
            v=[]
            for c in centers(r):
                ph=Ph(c,r,inn); cs=cuts(ph)
                ap=[K for K in cs if abs(K[0]+.5-c[0])<=3.1 and K[1]+.5>c[1]]
                rest=[K for K in cs if K not in ap]; pick=ap+[rest[i] for i in rng.choice(len(rest),min(4,len(rest)),replace=False)] if rest else ap
                if d==5: pick=pick[::3]
                for K in pick: v.append((analyse(ph,K,d),c,K))
            q=np.array([x[0] for x in v if x[0]!='notie']); out[d]=q
        w=max((x for x in v if x[0]!='notie'),key=lambda x:x[0])
        print(inn,r,' '.join('d=%d n=%d inf=%d med=%.1e max=%.1e'%(d,len(q),np.isinf(q).sum(),np.median(q),q[np.isfinite(q)].max(initial=0)) for d,q in out.items()),'%.0fs'%(time.time()-t0),flush=True)
