import sys,time; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','gal'))
from galmp import *
import numpy as np
import gal, cmp5
from gal import VG, quad, mu_of as mu_d, LAMBDA
def dp_solve(N,m=3,al=0.25):
    h=1.0/N; V=VG(N,m,(al*h,al*h+0.5)); xq,wq=quad(V.breaks()); P,dP=V.eval(xq); mu=mu_d((xq-al*h)%1.0)
    K=(dP*(mu*wq)[:,None]).T @ dP; rhs=-LAMBDA*((dP*(mu*wq)[:,None]).sum(0))
    xn=np.arange(N)*h; Pn,_=V.eval(xn+1e-12*h); rowc=Pn.mean(0); nd=V.nd
    A=np.zeros((nd+1,nd+1)); A[:nd,:nd]=K; A[:nd,nd]=rowc; A[nd,:nd]=rowc
    c=np.linalg.solve(A,np.concatenate([rhs,[0.0]]))[:nd]; uh=Pn @ c
    cs=cmp5.Case(N,al); ue=cmp5.exact(cs,1)[0]
    dg=np.sqrt(np.diag(K)); Ks=K/np.outer(dg,dg); ev=np.sort(np.linalg.eigvalsh((Ks+Ks.T)/2)); pos=ev[ev>1e-9*ev.max()]; cond=float(ev.max()/pos.min())
    return uh-uh.mean(), ue-ue.mean(), cond
res={}
for N in (32,64,128):
    t0=time.time(); E,uh,ue,K,rowc=solve_test1(N); tm=time.time()-t0
    ud,ued,cond=dp_solve(N)
    mpu=np.array([float(x) for x in uh]); mpm=mpu-mpu.mean()
    Edp=np.abs(ud-ued).max(); diff=np.abs(ud-mpm).max(); umax=np.abs(ued).max()
    res[N]=dict(Emp=E,Edp=float(Edp),diff=float(diff),cond=cond,ratio=float(Edp/(2.2e-16*cond*umax)),time=tm)
    print("N=%d E_mp=%s E_dp=%.3e |u_dp-u_mp|=%.3e (ratio %.2f) cond=%.2e E_dp/(eps cond umax)=%.2f time=%.1fs"%(N,mp.nstr(E,5),Edp,diff,diff/Edp,cond,Edp/(2.2e-16*cond*umax),tm),flush=True)
    if N==64:
        setdps(60); E60,*_=solve_test1(64); setdps(40)
        print("  N=64 dps40 vs dps60: |dE|=%s  E60=%s"%(mp.nstr(abs(E-E60),3),mp.nstr(E60,5)),flush=True)
