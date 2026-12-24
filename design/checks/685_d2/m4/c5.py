from tv import *
rng=np.random.default_rng(2);N=8
def c2(c,R,w):
    f,bad,_=field(N,c,R,w);m=0
    for z,T in f.items():
        A=np.array([t[:3] for t in T]).mean(1);m=max(m,np.max(np.linalg.norm(np.array([t[3] for t in T])-w(A,np.tile(z,(len(A),1))),axis=1))/w.g[z]**.5)
    return m,bad
ws=[W(N,'rough',rng) for _ in range(5)]+[W(N,'smooth',rng)]
for eps in (1e-1,1e-2,1e-3,1e-4,1e-5,1e-6):
    o=[]
    for sg in (1,-1):
        for cf in [((.5,.5),(2+sg*eps)/8),((.5,.5),(3+sg*eps)/8),((.531,.5+.0),(2+sg*eps)/8),((.5+eps/8,.47),(2+3*sg*eps)/8)]+[(cc,np.hypot(round((cc[0]+.17)*8)/8-cc[0],round((cc[1]+.17)*8)/8-cc[1])+sg*eps/8) for cc in ((.5131,.4873),(.4711,.5307),(.44,.46))]:
            for w in ws: o.append(c2(np.array(cf[0]),cf[1],w))
    print('C5 隙間 %g h: C2 の最大 %.2f 裏返り %d / %d'%(eps,max(a[0] for a in o),sum(a[1]>0 for a in o),len(o)),flush=True)
o=[c2(.4+.2*rng.random(2),.2+.1*rng.random(),w) for _ in range(300) for w in ws[:2]];print('C5 乱数 600: 最大 %.2f 裏返り %d'%(max(a[0] for a in o),sum(a[1]>0 for a in o)))
