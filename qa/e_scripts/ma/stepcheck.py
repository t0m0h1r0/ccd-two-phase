from ma import *
for nm,kw in (("main",dict()),("r1000_m1",dict(muB=1.0))):
    cf=Cfg(64,**kw); c=cf.init("M2"); ints=list(cf.ints0); mx=-1; mn=1
    for n in range(64):
        dt=cf.T/64
        c,ints,nd,bef=cf.transport(c,ints,dt/2); r=(bef-2*nd)/bef-1; mx=max(mx,r); mn=min(mn,r)
        c,E0,E1,res,vd=cf.visc(c,ints,dt,(n+0.5)*dt,True)
        c,ints,nd,bef=cf.transport(c,ints,dt/2); r=(bef-2*nd)/bef-1; mx=max(mx,r); mn=min(mn,r)
    print(nm,"per-step after/before-1: max %.2e min %.2e"%(mx,mn))
