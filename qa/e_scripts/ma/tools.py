from ma import *
import s3qr, s3dir
ok=True
def row(n,c,d):
    global ok; ok&=bool(c); print(("PASS " if c else "FAIL ")+n+" : "+d,flush=True)
# T1 single-mode CN amplification (U=0, ratio 1 constants, viscous only)
cf=Cfg(32,rhoB=1.0,muB=1.0,U=0.0)
ints=cf.ints0; xq,wq=quad(cf.breaks(ints)); P,dP=cf.eval(xq,ints); M=(P*(1.0*wq)[:,None]).T @ P; K=(dP*(1.0*wq)[:,None]).T @ dP
import scipy.linalg as sl
lam,Vv=sl.eigh(K,M); idx=np.argsort(lam); lam=lam[idx]; Vv=Vv[:,idx]
j=1; l=lam[j]; c0=Vv[:,j]
def cn_run(K_,T=0.25):
    dt=T/K_; c=c0.copy()
    for n in range(K_): c,_,_,_,_=cf.visc(c,ints,dt,0.0,False)
    return c
errs=[];rel=[]
for K_ in (32,64,128):
    c=cn_run(K_); dt=0.25/K_; z=l*dt; g=((1-z/2)/(1+z/2))**K_
    amp=(c0 @ M @ c)/(c0 @ M @ c0)          # M-projection amplitude on the mode (other undamped stiff roundoff modes excluded)
    rel.append(abs(amp-g)/abs(g)); errs.append(abs(amp-np.exp(-l*0.25)))
sl_=[np.log2(errs[i]/errs[i+1]) for i in range(2)]
row("T1 CN single-mode amplification exact (M-projected amplitude rel<=1e-9; tool-design change: full-vector compare is polluted by undamped stiff roundoff modes) and error order 2.0+-0.1",max(rel)<=1e-9 and all(abs(q-2)<=0.1 for q in sl_),"lambda=%.3f rel=%s slopes=%s"%(l,["%.1e"%r for r in rel],["%.2f"%q for q in sl_]))
# T2 transport only vs s3qr (direct chi space), same config
N=32; ints0=(0.237,0.726); rr=1000.0; cfl=0.4; h=1/N
s3qr.Space=s3dir.Space3
ref=s3qr.run_qr(N,3,ints0,rr,cfl,field="X",scale=False)
cf2=Cfg(N,rhoB=rr,muB=rr,delta=0.489,alpha0=0.0,U=1.0,T=0.25,kind="chi"); cf2.ints0=list(ints0)
X_,Y_=ints0
def Fx(x,t):
    xx=x-t; z=(xx-X_)%1.0; return (1+0.5*np.sin(2*np.pi*xx)+0.25*np.cos(4*np.pi*xx))*np.minimum(z/(Y_-X_),(1-z)/(1-Y_+X_))
xq,wq=quad(cf2.breaks(cf2.ints0)); P,_=cf2.eval(xq,cf2.ints0); sw=np.sqrt(cf2.rho(xq,cf2.ints0)*wq)
c=np.linalg.lstsq(sw[:,None]*P,sw*Fx(xq,0.0),rcond=None)[0]; ints=list(ints0)
nst=int(np.ceil(0.25/(cfl*h)-1e-12)); dts=[cfl*h]*(nst-1)+[0.25-cfl*h*(nst-1)]; gmax=0.0
for dt in dts:
    c,ints,nd_,bef=cf2.transport(c,ints,dt); gmax=max(gmax,(bef-2*nd_)/bef-1)
cell=np.arange(N)*h; xf=np.concatenate([(cell[:,None]+(np.arange(12)+0.5)[None,:]/12*h).ravel(),np.array(ints),np.array(ints)+1e-12,np.array(ints)-1e-12])%1.0
Pf,_=cf2.eval(xf,ints); uf=Pf @ c; d=np.abs(uf-ref['uf']).max()/np.abs(ref['uf']).max()
row("T2 transport step == s3qr (direct space, independent earlier code) rel<=1e-8",d<=1e-8,"max rel diff %.2e ; Linf(me)=%.4e Linf(ref)=%.4e ; per-step energy ratio-1 max %.1e"%(d,np.abs(uf-Fx(xf,0.25)).max(),ref['Linf'],gmax))
row("T2b transport energy non-increasing per step (after/before-1 <=1e-12)",gmax<=1e-12,"max(after/before-1)=%.2e"%gmax)
# T4 energy identity: M3 free decay ratio 1000, N=64 K=32
cf3=Cfg(64); un,c,ints,dg=cf3.run(32,mode="M3")
xq,wq=quad(cf3.breaks(ints)); P,_=cf3.eval(xq,ints); E1=0.5*(cf3.rho(xq,ints)*wq) @ ((P @ c)**2)
c0=cf3.init("M3"); xq0,wq0=quad(cf3.breaks(cf3.ints0)); P0,_=cf3.eval(xq0,cf3.ints0); E0=0.5*(cf3.rho(xq0,cf3.ints0)*wq0) @ ((P0 @ c0)**2)
res=abs((E1-E0)+dg['visc']+dg['numdiss'])/E0
row("T4 CN energy residual <=1e-10 and budget E1-E0=-visc-numdiss <=1e-9",dg['cnres']<=1e-10 and res<=1e-9,"cnres=%.1e budget=%.1e  E0=%.4e E1=%.4e visc=%.3e numdiss=%.3e"%(dg['cnres'],res,E0,E1,dg['visc'],dg['numdiss']))
row("T4b numerical dissipation of transport >= -1e-12*E0",dg['numdiss']>=-1e-12*E0,"numdiss=%.3e"%dg['numdiss'])
print("ALL PASS" if ok else "SOME FAIL")
