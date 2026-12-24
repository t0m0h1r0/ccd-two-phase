# why the vertex slope of the theta row is 1.6/1.2: per-K eps and s (rules only, same tile.py), with / without theta, and with the line |d|=W shifted
import sys,json,math; from v2 import *
P=pick()[0]; ph,ct,_,_=one(P,24,.75,'vortex'); s=Sp(ph); xt=XT(s,0); top=ph.c[1]+ph.r
ends_=ends; loc=lambda q:[(0,q[0]+a-2,q[1]+b-2) for a in range(6) for b in range(5)]+[(1,q[0]+a-2,q[1]+b-2) for a in range(5) for b in range(6)]
g1,w1=gl(6); g1=(g1+1)/2; w1=w1/2; hx=np.repeat(g1,6);hy=np.tile(g1,6);hw=np.repeat(w1,6)*np.tile(w1,6)
bandf=lambda K:not all(ph.full(K[0]+a,K[1]+b) for a in (-1,0,1) for b in (-1,0,1))
KV=[(ct[0]+a,ct[1]+b) for a in range(-4,5) for b in range(-3,3) if ph.meets(ct[0]+a,ct[1]+b) and bandf((ct[0]+a,ct[1]+b)) and abs(ct[0]+a+.5-ph.c[0])<=3.5 and ct[1]+b+1.5>top-1.5]
LW={}
for K in KV:
    rd=set()
    for e in loc(K):
        for q,_ in ([(e,1.)] if xt.free(e) else xt.tie(e)): rd|=set(ends_(q))
    C=sorted({(j[0]+a,j[1]+b) for j in rd for a in range(-3,3) for b in range(-3,3) if s.full(j[0]+a,j[1]+b)})
    H=sum((lambda m:(m.T*hw)@m)(mono(q[0]+hx,q[1]+hy,ct)) for q in C); LW[K]=np.linalg.inv(np.linalg.cholesky(H))
def meas(N,kind,dR=0.):
    _,_,v,D=one(P,N,.75,kind)
    if kind=='theta': v.th=v.th[:5]+(ph.r+dR,)
    o={}
    for K in KV:
        T=[tile.Tile(ph,K,D,v,z,True) for z in ('new','old')]; a,b=[t.rule(0) for t in T]; wb=b[2]*(a[2].sum()/b[2].sum()); qa=mono(a[0],a[1],ct)@LW[K].T; qb=mono(b[0],b[1],ct)@LW[K].T
        S=np.linalg.norm(((qa.T*a[2])@qa-(qb.T*wb)@qb)[:,1:]); cr=[0,0.,0]
        if kind=='theta':
            for p in list(T[1].pieces()):
                t=tile.Tile(ph,K,D,v,'old',True); t.pieces=lambda p=p:iter([p]); q=t.rule(0); X,Y=t.mid(q[0],q[1]); d=ph.r+dR-np.hypot(X-ph.c[0],Y-ph.c[1]); cr[2]+=1
                if d.min()<v.th[1]<d.max(): cr[0]+=1; cr[1]+=q[2].sum()
        o[K]=(epK(a,b,K),S,cr,a[2].sum())
    return o
if __name__=='__main__':
    print('vertex K',KV,flush=True); R={}
    for N in (NS if len(sys.argv)<2 else [int(a) for a in sys.argv[1:]]):
        z=meas(N,'vortex'); R[N,'none']=(max(x[0] for x in z.values()),max(x[1] for x in z.values()))
        for j in range(8):
            dR=((j+4)%8-4)/8; o=meas(N,'theta',dR); ke=max(o,key=lambda K:o[K][0]); ks=max(o,key=lambda K:o[K][1]); R[N,dR]=(o[ke][0],o[ks][1])
            print(N,'dR %+.3f'%dR,'eps %.2e at %s s %.2e at %s'%(o[ke][0],ke,o[ks][1],ks),'| no-theta %.1e %.1e'%R[N,'none'],'| cross pieces %d/%d area %.2f of %.2f'%(sum(x[2][0] for x in o.values()),sum(x[2][2] for x in o.values()),sum(x[2][1] for x in o.values()),sum(x[3] for x in o.values())),flush=True)
            if j==0: print('   per K',{K:('%.1e'%x[0],'%.1e'%x[1],x[2][0],'%.2f'%(x[2][1]/x[3])) for K,x in o.items()})
    ds=[((j+4)%8-4)/8 for j in range(8)]
    for q,nm in ((0,'eps'),(1,'s')):
        for lab,f in (('max over shifts',max),('median',lambda x:sorted(x)[4]),('min',min)):
            x=[f([R[N,d][q] for d in ds]) for N in NS]; print(nm,lab,' '.join('%.2e'%a for a in x),['%.2f'%(math.log(a/b)/math.log(n/m)) for a,b,m,n in zip(x,x[1:],NS,NS[1:])])
