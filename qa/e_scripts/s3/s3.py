import numpy as np, sys, time, io, contextlib
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','t1'))
with contextlib.redirect_stdout(io.StringIO()):
    from fam import build
gx,gw=np.polynomial.legendre.leggauss(6); gx=(gx+1)/2; gw=gw/2
def Hs(t):
    return np.array([1-10*t**3+15*t**4-6*t**5, t-6*t**3+8*t**4-3*t**5, .5*t**2-1.5*t**3+1.5*t**4-.5*t**5,
                     10*t**3-15*t**4+6*t**5, -4*t**3+7*t**4-3*t**5, .5*t**3-t**4+.5*t**5])
def g1(xi): return xi*(1-xi)
def g2(xi): return xi*(1-xi)*(xi-0.5)
def g3(xi): return xi**2*(1-xi)**2
def bfun(k,x,s):
    xi=(x-s)%1.0
    if k==1: return g1(xi)/2
    if k==2: return g2(xi)/6
    if k==3: return -g3(xi)/24
    if k==4:   # periodic function with a jump in the 4th derivative: -B_5({xi})/5! + const (E's choice for K_4)
        return -(xi**5-2.5*xi**4+(5/3)*xi**3-xi/6)/120.0
    raise ValueError
NOISE=[0.0]
class Ring:
    """CCD data for N nodes (uniform periodic)"""
    def __init__(self,N):
        self.N=N; h=1.0/N; self.h=h
        x,A,B=build(N,None); Z=-np.linalg.solve(A,B)
        D=np.zeros((N,6,N))
        for e in range(N):
            ep=(e+1)%N
            for off,j in ((0,e),(3,ep)):
                D[e,off,j]+=1.0
                D[e,off+1]+=h*Z[2*j]/h              # L*u' = z1  (L=h)
                D[e,off+2]+=Z[2*j+1]               # L^2 u'' = z2
        self.D=D
class Space:
    def __init__(self,ring,m,ints,scale=False):
        self.scale=scale; self.R=ring; self.N=ring.N; self.m=m; self.ints=list(ints)
        self.nd=self.N+m*len(ints)
        nodes=np.arange(self.N)*ring.h
        self.bn=[[bfun(k,nodes,s) for k in range(1,m+1)] for s in self.ints]
    def ccd(self,x):
        N=self.N; xs=(np.asarray(x)%1.0)*N; e=np.minimum(np.floor(xs).astype(int),N-1); t=xs-e
        H=np.array([Hs(tt) for tt in t])                  # (nq,6)
        return np.einsum('qa,qaj->qj',H,self.R.D[e])
    def eval(self,x):
        x=np.asarray(x)%1.0; P=self.ccd(x); cols=[P]
        for i,s in enumerate(self.ints):
            for k in range(1,self.m+1):
                bx=bfun(k,x,s)
                Pn=P*(1.0+NOISE[0]*np.cos(7.0*np.arange(P.shape[0]))[:,None]) if NOISE[0]>0 else P
                chi=bx-Pn @ self.bn[i][k-1]
                cols.append((chi*(self.R.h**(-k) if self.scale else 1.0))[:,None])
        return np.hstack(cols)
def rho_of(x,ints,r,w):
    return np.where(((np.asarray(x)-ints[0])%1.0)<w,r,1.0)
def quad(breaks):
    b=np.unique(np.mod(np.round(np.array(breaks),14),1.0)); b=np.concatenate([b,[b[0]+1.0]])
    xs=[];ws=[]
    for a,c in zip(b[:-1],b[1:]):
        if c-a<1e-13: continue
        xs.append(a+gx*(c-a)); ws.append(gw*(c-a))
    return np.concatenate(xs),np.concatenate(ws)
def run(N,m,ints0,r,cfl,T=0.25,field="S",p=0,const=False,want_G=True):
    ring=Ring(N); h=1.0/N; wband=ints0[1]-ints0[0]
    def Fexact(x,t):
        if const: return np.ones_like(x)
        v=1+0.5*np.sin(2*np.pi*(x-t))+0.25*np.cos(4*np.pi*(x-t))
        if field=="X":
            xx=x-t; X_,Y_=ints0; z=(xx-X_)%1.0
            gtri=np.minimum(z/(Y_-X_),(1-z)/(1-Y_+X_))
            v=(1+0.5*np.sin(2*np.pi*xx)+0.25*np.cos(4*np.pi*xx))*gtri
        if field=="T":
            xx=x-t; X_,Y_=ints0; wd=Y_-X_
            u_=(xx-X_)%1.0
            tri=np.where(u_<wd,1.0-u_/wd,(u_-wd)/(1.0-wd))      # periodic triangle: peak at X (=1), trough at Y (=0), kinks at X and Y
            v=(1+0.5*np.sin(2*np.pi*xx)+0.25*np.cos(4*np.pi*xx))*(1.0+tri)
        if field=="G":
            xx=x-t; gg=np.ones_like(xx)
            for s_ in ints0:
                xi=(xx-s_)%1.0; gg=gg+xi*(1-xi)*np.exp(xi)
            v=(1+0.5*np.sin(2*np.pi*xx)+0.25*np.cos(4*np.pi*xx))*gg
        if field=="K":
            for s in ints0: v=v+bfun(p,x-t,s)
        return v
    sp0=Space(ring,m,ints0)
    br=[np.arange(N)*h,np.array(ints0)]
    xq,wq=quad(np.concatenate(br)); Phi=sp0.eval(xq); rho=rho_of(xq,ints0,r,wband)
    M0=(Phi*(rho*wq)[:,None]).T @ Phi
    c=np.linalg.solve(M0,(Phi*(rho*wq)[:,None]).T @ Fexact(xq,0.0))
    mom0=(rho*wq) @ (Phi @ c); t=0.0; sp=sp0; ints=list(ints0)
    Tw=np.eye(sp.nd); conds=[cond:=np.linalg.cond(M0)]; gsteps=[]; M_prev=M0
    nst=int(np.ceil(T/(cfl*h)-1e-12)); dts=[cfl*h]*(nst-1)+[T-cfl*h*(nst-1)]
    for dt in dts:
        t1=t+dt; ints1=[(s+dt)%1.0 for s in ints]
        sp1=Space(ring,m,ints1)
        brk=np.concatenate([np.arange(N)*h,(np.arange(N)*h+dt)%1.0,np.array(ints1)])
        xq,wq=quad(brk); rho1=rho_of(xq,ints1,r,wband)
        P1=sp1.eval(xq); P0=sp.eval(xq-dt)
        W=(rho1*wq)[:,None]
        M1=(P1*W).T @ P1; Bm=(P1*W).T @ P0
        A=np.linalg.solve(M1,Bm)
        c=A @ c; Tw=A @ Tw; conds.append(np.linalg.cond(M1))
        # per-step amplification g_n
        Lp=np.linalg.cholesky(M_prev); Lc=np.linalg.cholesky(M1)
        gsteps.append(np.linalg.norm(Lc.T @ A @ np.linalg.inv(Lp.T),2))
        sp=sp1; ints=ints1; M_prev=M1; t=t1
    # final errors
    brk=np.concatenate([np.arange(N)*h,np.array(ints)]); xe,we=quad(brk); rhoe=rho_of(xe,ints,r,wband)
    Pe=sp.eval(xe); err=Pe @ c-Fexact(xe,t)
    L2=np.sqrt((rhoe*we) @ err**2)/np.sqrt((rhoe*we) @ Fexact(xe,t)**2)
    if field in ('T','X'):
        cell=np.arange(N)*h; xf=np.concatenate([(cell[:,None]+(np.arange(12)+0.5)[None,:]/12*h).ravel(),np.array(ints),np.array(ints)+1e-12,np.array(ints)-1e-12])%1.0
    else:
        xf=np.linspace(0,1,40*N,endpoint=False)+0.31/(40*N)
    Linf=np.abs(sp.eval(xf) @ c-Fexact(xf,t)).max()
    mom1=(rhoe*we) @ (Pe @ c)
    out=dict(L2=L2,Linf=Linf,dmom=abs(mom1-mom0)/abs(mom0),cond_max=max(conds),cond0=conds[0],
             gmax=max(gsteps),maxdev1=np.abs(Pe @ c-1).max() if const else None)
    if want_G:
        L0=np.linalg.cholesky(M0); LT=np.linalg.cholesky(M_prev)
        out['G_T']=np.linalg.norm(LT.T @ Tw @ np.linalg.inv(L0.T),2)
    return out
if __name__=="__main__":
    t0=time.time(); o=run(32,2,(0.237,0.726),1000.0,0.4); print(o,time.time()-t0)
