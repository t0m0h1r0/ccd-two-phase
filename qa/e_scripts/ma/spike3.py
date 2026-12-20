from ma import *
for fix in (False,True):
    cf=Cfg(64,steady=True,tiefix=fix); K=96; T=cf.T; dt=T/K; N=64; h=1/N
    c=cf.init("M2"); ints=list(cf.ints0)
    for n in range(4):
        c,ints,_,_=cf.transport(c,ints,dt/2); c,*_=cf.visc(c,ints,dt,(n+0.5)*dt,True); c,ints,_,_=cf.transport(c,ints,dt/2)
    tau0=(1.0/N-ints[0]); out={}
    for name,d in (("exact",0.0),("-1e-12",-1e-12*h),("+1e-12",1e-12*h),("-1e-9",-1e-9*h),("+1e-9",1e-9*h)):
        cn,i1,nd,bef=cf.transport(c,ints,tau0+d); out[name]=cf.nodal(cn,i1)
    print("tiefix=%s: max|u(name)-u(-1e-9)|:"%fix,{k:"%.2e"%np.abs(v-out["-1e-9"]).max() for k,v in out.items()})
    xs=np.linspace(0.001,0.999,2001); xs=xs[np.abs(xs*N-np.round(xs*N))>1e-6]
    P0,dP0=cf.eval(xs,[1.0/N,0.5+1.0/N])
    for d in (-1e-12*h,1e-12*h,-1e-9*h,1e-9*h):
        P,dP=cf.eval(xs,[1.0/N+d,0.5+1.0/N+d]); print("   Phi(s=a*+%.0e h)-Phi(a*): max|val|=%.2e max|der|=%.2e"%(d/h,np.abs(P-P0).max(),np.abs(dP-dP0).max()))
