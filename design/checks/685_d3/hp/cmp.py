from h import *
PL={p[0]:p for p in places()}; _,ph,ct,d=PL['in r=20 45 normal']; K=(14,14); W=4
def blk(s,xt,zero):
    rd=set(); loc=[(0,K[0]+a-2,K[1]+b-2) for a in range(6) for b in range(5)]+[(1,K[0]+a-2,K[1]+b-2) for a in range(5) for b in range(6)]
    T={}
    for e in loc:
        t=[(e,1.)] if xt.free(e) else xt.tie(e); T[e]={k:float(v.p)/float(v.q) if hasattr(v,'p') else v for k,v in t}
        for k,_ in t: rd|=set(ends(k))
    return sorted({(j[0]+a,j[1]+b) for j in rd for a in range(-3,3) for b in range(-3,3) if s.full(j[0]+a,j[1]+b)}),T
s=Sp(ph);x=XT(s,0);P,T=blk(s,x,0); s2=SpQ(ph);x2=XTq(s2,0);P2,T2=blk(s2,x2,0)
print(len(P),len(P2),set(P)^set(P2))
print('tie res',x.res,'grow',x.mx,x2.mx)
for e in T:
    ks=set(T[e])|set(T2[e]); m=max(abs(T[e].get(k,0)-T2[e].get(k,0)) for k in ks)
    if m>1e-10: print(e,len(T[e]),len(T2[e]),'diff %.2e'%m,'max %.2e'%max(abs(v) for v in T[e].values()),'norm %.10g %.10g'%(sum(v*v for v in T[e].values())**.5,sum(v*v for v in T2[e].values())**.5))
ov=[(j,s.tie(j) and max(abs(v) for _,v in s.tie(j))) for j in [(17,17),(16,17)] if not s.inner(j)]; print(ov)
