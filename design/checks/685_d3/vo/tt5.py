import time; from v2 import *; import th
for pl in pick():
    nm,ph,ct,_=[p for p in PL if p[0]==pl[0]][0]
    for N in (24,72):
        _,_,v,D=one(pl,N,.75,'fold1')
        for side in ('new','old'):
            t=time.time(); psi,T,c0,c1=th.make(ph,v,D,1.,2.,side); q=np.linspace(-3.1,3.1,1777); X,Y=psi.fwd(*c0(q)[0].T); T.it=0; X1,Y1=T.fwd(X,Y); d0=c1.frame(X,Y)[1]; d1=c1.frame(X1,Y1)[1]; qf=c1.foot(X,Y)
            print(nm,N,side,'gap %.2e tail %.1e close %.1e beta %.1e'%(T.gap,T.tail,T.close,T.beta),'after %.1e'%np.abs(d1).max(),'E jump %.1e'%abs(T.E(np.array([3.14159265]))-T.E(np.array([-3.14159265])))[0],'Emax %.1e'%np.abs(T.E(qf)).max(),'its',T.it,'%.2fs'%(time.time()-t))
