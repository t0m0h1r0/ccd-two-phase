import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1")
import numpy as np, time, sys, pickle
import s3, s3loc, s3dir
from s3 import *
def make_membrane(chi_cls):
    class SpaceM(Space):
        """A's membrane set: chi1,chi2,chi3 at s1, chi1 at s2, B2, B3 (analytic, inside (s1,s2))"""
        def __init__(self,ring,m,ints,scale=False):
            super().__init__(ring,m,ints); self.base=chi_cls(ring,3,ints); self.nd=ring.N+6
        def eval(self,x):
            x=np.asarray(x)%1.0; N=self.N
            full=self.base.eval(x)       # [P(N), chi1(s1),chi2(s1),chi3(s1), chi1(s2),chi2(s2),chi3(s2)]
            sel=[full[:,:N],full[:,N:N+3],full[:,N+3:N+4]]
            s1,s2=self.ints; w=(s2-s1)%1.0; u=(x-s1)%1.0; inm=(u<w)
            B2=np.where(inm,u*(w-u)/2,0.0)/w**2          # E divides by w^2 (column scale only: QR is scale-invariant)
            B3=np.where(inm,u*(w-u)*(2*u-w)/3,0.0)/w**3
            sel+= [B2[:,None],B3[:,None]]
            return np.hstack(sel)
    return SpaceM
def run_int(N,SP,ints0,r,cfl=0.4,T=0.25,const=False,carried=True,tag=""):
    ring=Ring(N); h=1.0/N; wband=ints0[1]-ints0[0]; dt=cfl*h
    nst=int(round(T/dt)); assert abs(nst*dt-T)<1e-12
    per=1
    while abs(per*cfl-round(per*cfl))>1e-9: per+=1
    brk=np.concatenate([(np.arange(N)*h-k*dt)%1.0 for k in range(per)]+[np.array(ints0)])
    xf,wf=quad(brk); rho=rho_of(xf,ints0,r,wband); sw=np.sqrt(rho*wf)
    def Fexact(x,t):
        if const: return np.ones_like(x)
        xx=x-t; X_,Y_=ints0; z=(xx-X_)%1.0
        return (1+0.5*np.sin(2*np.pi*xx)+0.25*np.cos(4*np.pi*xx))*np.minimum(z/(Y_-X_),(1-z)/(1-Y_+X_))
    def space(t): return SP(ring,3,[(s+t)%1.0 for s in ints0])
    sp=space(0.0); P=sp.eval(xf%1.0); Q,R=np.linalg.qr(sw[:,None]*P)
    c=np.linalg.lstsq(sw[:,None]*P,sw*Fexact(xf,0.0),rcond=None)[0]
    mom0=(rho*wf) @ (P @ c); Eall=np.eye(P.shape[1]); gmax=0.0; Rn=R; Qn=Q; EallQ=np.eye(P.shape[1])
    for n in range(1,nst+1):
        t=n*dt; sp1=space(t); P1=sp1.eval((xf+t)%1.0); Q1,R1=np.linalg.qr(sw[:,None]*P1)
        P0=P if carried else sp.eval((xf+t-dt)%1.0)
        Bn=Q1.T @ (sw[:,None]*P0); c=np.linalg.solve(R1,Bn @ c); En=Bn @ np.linalg.inv(Rn)
        Eall=En @ Eall; gmax=max(gmax,np.linalg.norm(En,2))
        if carried: EallQ=(Q1.T @ Qn) @ EallQ
        sp=sp1; Rn=R1; P=P1; Qn=Q1
    mom1=(rho*wf) @ (P @ c)
    ie=[(s+T)%1.0 for s in ints0]
    xe=np.concatenate([((np.arange(N)*h)[:,None]+(np.arange(12)+0.5)[None,:]/12*h).ravel(),np.array(ie),np.array(ie)+1e-12,np.array(ie)-1e-12])%1.0
    uf=sp.eval(xe) @ c
    return dict(G_TQ=np.linalg.norm(EallQ,2),uf=uf,Linf=np.abs(uf-Fexact(xe,T)).max(),G_T=np.linalg.norm(Eall,2),gmax=gmax,dmom=abs(mom1-mom0)/abs(mom0),maxdev1=np.abs(uf-1).max() if const else None,condR=np.linalg.cond(Rn))
