import time; from v2 import *; import th
P=pick()[0]; ph=PL[1][1]; ct=PL[1][2]
for N,kind in ((24,'fold1'),(48,'fold1'),(72,'fold1'),(48,'vortex'),(72,'vortex')):
    _,_,v,D=one(P,N,.75,kind)
    for side in ('new','old'):
        t=time.time(); psi,T,c0,c1=th.make(ph,v,D,1.,2.,side); q=np.linspace(np.pi/2-.8,np.pi/2+.8,777); X,Y=psi.fwd(*c0(q)[0].T); T.it=0; X1,Y1=T.fwd(X,Y); _,d0,*_=c1.frame(X,Y); _,d1,*_=c1.frame(X1,Y1)
        rng=np.random.default_rng(1); x=rng.uniform(-6,7,400); y=rng.uniform(16.2,21,400); x1,y1,J=T.fwd(x,y,True); h=1e-4; f=lambda a,b:np.stack(T.fwd(a,b),-1); Jx=(f(x+h,y)-f(x-h,y))/2/h; Jy=(f(x,y+h)-f(x,y-h))/2/h
        print(N,kind,side,'gap %.2e resid %.1e tail %.1e'%(T.gap,T.gres,T.tail),'after %.1e'%np.abs(d1).max(),'Emax %.1e'%np.abs(T.E(q)).max(),'its',T.it,'det-1 %.1e'%np.abs(np.linalg.det(J)-1).max(),'jac err %.1e of %.1e'%(max(np.abs(Jx-J[...,0]).max(),np.abs(Jy-J[...,1]).max()),np.abs(J-np.eye(2)).max()),'%.2fs'%(time.time()-t))
