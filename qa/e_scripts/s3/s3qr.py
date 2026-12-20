import numpy as np, time
from s3 import *
def run_qr(N,m,ints0,r,cfl,T=0.25,field="S",p=0,const=False,scale=True):
    ring=Ring(N); h=1.0/N; wband=ints0[1]-ints0[0]
    def Fexact(x,t):
        if const: return np.ones_like(x)
        xx=x-t
        if field=="X":
            X_,Y_=ints0; z=(xx-X_)%1.0; return (1+0.5*np.sin(2*np.pi*xx)+0.25*np.cos(4*np.pi*xx))*np.minimum(z/(Y_-X_),(1-z)/(1-Y_+X_))
        if field=="G":
            gg=np.ones_like(xx)
            for s_ in ints0:
                xi=(xx-s_)%1.0; gg=gg+xi*(1-xi)*np.exp(xi)
            return (1+0.5*np.sin(2*np.pi*xx)+0.25*np.cos(4*np.pi*xx))*gg
        v=1+0.5*np.sin(2*np.pi*xx)+0.25*np.cos(4*np.pi*xx)
        if field=="K":
            for s in ints0: v=v+bfun(p,xx,s)
        return v
    sp=Space(ring,m,ints0,scale=scale)
    xq,wq=quad(np.concatenate([np.arange(N)*h,np.array(ints0)])); Phi=sp.eval(xq); rho=rho_of(xq,ints0,r,wband); sw=np.sqrt(rho*wq)
    Q,R0=np.linalg.qr(sw[:,None]*Phi); c=np.linalg.lstsq(sw[:,None]*Phi,sw*Fexact(xq,0.0),rcond=None)[0]
    mom0=(rho*wq) @ (Phi @ c); t=0.0; ints=list(ints0); Rn=R0; E_all=np.eye(sp.nd); gmax=0.0
    nst=int(np.ceil(T/(cfl*h)-1e-12)); dts=[cfl*h]*(nst-1)+[T-cfl*h*(nst-1)]
    for dt in dts:
        ints1=[(s+dt)%1.0 for s in ints]; sp1=Space(ring,m,ints1,scale=scale)
        brk=np.concatenate([np.arange(N)*h,(np.arange(N)*h+dt)%1.0,np.array(ints1)])
        xq,wq=quad(brk); rho1=rho_of(xq,ints1,r,wband); sw=np.sqrt(rho1*wq)
        P1=sp1.eval(xq); P0=sp.eval(xq-dt)
        Q1,R1=np.linalg.qr(sw[:,None]*P1)
        Bn=Q1.T @ (sw[:,None]*P0)            # c_{n+1}=R1^-1 Bn c_n
        c=np.linalg.solve(R1,Bn @ c)
        En=Bn @ np.linalg.inv(Rn)             # norm coordinates a=R c
        E_all=En @ E_all; gmax=max(gmax,np.linalg.norm(En,2))
        sp=sp1; ints=ints1; Rn=R1; t+=dt
    brk=np.concatenate([np.arange(N)*h,np.array(ints)]); xe,we=quad(brk); rhoe=rho_of(xe,ints,r,wband)
    Pe=sp.eval(xe); err=Pe @ c-Fexact(xe,t)
    L2=np.sqrt((rhoe*we) @ err**2)/np.sqrt((rhoe*we) @ Fexact(xe,t)**2)
    if field in ('T','X'):
        cell=np.arange(N)*h; xf=np.concatenate([(cell[:,None]+(np.arange(12)+0.5)[None,:]/12*h).ravel(),np.array(ints),np.array(ints)+1e-12,np.array(ints)-1e-12])%1.0
    else: xf=np.linspace(0,1,40*N,endpoint=False)+0.31/(40*N)
    uf=sp.eval(xf) @ c; Linf=np.abs(uf-Fexact(xf,t)).max()
    mom1=(rhoe*we) @ (Pe @ c)
    return dict(uf=uf,L2=L2,Linf=Linf,dmom=abs(mom1-mom0)/abs(mom0),G_T=np.linalg.norm(E_all,2),gmax=gmax,maxdev1=np.abs(Pe @ c-1).max() if const else None,condR=np.linalg.cond(Rn))
if __name__=="__main__":
    print(run_qr(32,3,(0.237,0.726),1000.0,0.4,field="X"))
