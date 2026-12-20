import numpy as np, io, contextlib
from math import factorial
with contextlib.redirect_stdout(io.StringIO()):
    from diff2 import Model, floquet
    from jump import R1,R2,assemble
# quintic Hermite basis polynomials in t (coefficients, ascending)
HB=[np.array(c,float) for c in ([1,0,0,-10,15,-6],[0,1,0,-6,8,-3],[0,0,.5,-1.5,1.5,-.5],[0,0,0,10,-15,6],[0,0,0,-4,7,-3],[0,0,0,.5,-1,.5])]
P=np.polynomial.polynomial
def hder(m,t,h):
    """row of m-th derivative (in x) of the quintic Hermite basis at t -> weights on (u_k, h u'_k, h^2 u''_k, u_k1, h u'_k1, h^2 u''_k1) /h^m"""
    return np.array([P.polyval(t,P.polyder(b,m)) if m>0 else P.polyval(t,b) for b in HB])/h**m
def Lm_plain(Zfull,N,k,t,h,m):
    """row vector: m-th derivative at s of the Hermite built from plain-CCD jets of u (periodic)"""
    w=hder(m,t,h); row=np.zeros(N); k1=(k+1)%N
    for node,off in ((k,0),(k1,3)):
        e=np.zeros(N); e[node]=1.0
        row+=w[off]*e + w[off+1]*Zfull[2*node,:] + w[off+2]*Zfull[2*node+1,:]
    return row
class Alpha(Model):
    def __init__(self,N,rhoB,muB,th1,th2,mmax=3,**kw):
        self.mmax=mmax
        super().__init__(N,rhoB,muB,th1,th2,**kw)
    def _build(self):
        N,h=self.N,self.h; Ainv=self.Ainv; mm=self.mmax
        Z=-Ainv @ self.Bm
        rows=[]   # per interface, per m: Lm u row
        Tm=[]     # per interface: T[m][m'] = L_m[g_m'] / h^{m'}-scaled
        rm=[]
        for i in range(2):
            k=self.k[i]; a=self.al[i]
            Lrows=[Lm_plain(Z,N,k,a,h,m) for m in range(1,mm+1)]
            rows.append(Lrows)
            L0rows=getattr(self,'_L0',[]); L0rows.append(Lm_plain(Z,N,k,a,h,0)); self._L0=L0rows
            # windowed plain CCD of g_m'(x)=(x-s)_+^m'/m'! samples (units h=1 then rescale)
            W=40; n=2*W+2; xs=np.arange(-W,W+2)*1.0; s=a
            T=np.zeros((mm,mm))
            for mp in range(1,mm+1):
                u=np.where(xs>=s,(xs-s)**mp/factorial(mp),0.0)
                zex=np.zeros(2*n); 
                zex[0::2]=np.where(xs>=s,(xs-s)**(mp-1)/factorial(mp-1),0.0)
                zex[1::2]=np.where(xs>=s,(xs-s)**(mp-2)/factorial(mp-2),0.0) if mp>=2 else 0.0
                free=list(range(1,n-1)); pos={j:ix for ix,j in enumerate(free)}
                Mx=np.zeros((2*len(free),2*len(free))); b=np.zeros(2*len(free))
                for ii,ij in enumerate(free):
                    for rowk,R in ((0,R1),(1,R2)):
                        r=2*ii+rowk
                        for l in (-1,0,1):
                            j=ij+l; cu,c1,c2=R[l]; b[r]-=cu*u[j]
                            if j in pos: Mx[r,2*pos[j]]+=c1; Mx[r,2*pos[j]+1]+=c2
                            else: b[r]-=c1*zex[2*j]+c2*zex[2*j+1]
                zz=np.linalg.solve(Mx,b); z1=zex[0::2].copy(); z2=zex[1::2].copy()
                for ii,ij in enumerate(free): z1[ij]=zz[2*ii]; z2[ij]=zz[2*ii+1]
                kk=W+0
                d=np.array([u[kk],z1[kk],z2[kk],u[kk+1],z1[kk+1],z2[kk+1]])
                for m in range(1,mm+1):
                    T[m-1,mp-1]=(hder(m,a,1.0) @ d)
                T0=getattr(self,'_T0',{}); T0[(len(Tm),mp)]=float(hder(0,a,1.0) @ d); self._T0=T0      # L_m[g_mp] in h=1 units (dimensionless, derivative wrt x/h)
            Tm.append(T)
            # ratios r_m for this interface
            rl,ml,rr,mr=((self.rA,self.mA,self.rB,self.mB) if i==0 else (self.rB,self.mB,self.rA,self.mA))
            r1=ml/mr; r2=rr*ml/(rl*mr)
            rmap={1:r1,2:r2,3:r2*r1,4:r2**2,5:r2**2*r1}
            rm.append(np.array([rmap[m] for m in range(1,mm+1)]))
        # Jhat_m = (r_m -1) h^m v^(m); v^(m)=L_m u - sum_mp Jhat_mp/h^mp * L_m[g_mp]  (L_m[g_mp] with dimensional scaling: derivative order m of h^mp g(x/h) ...)
        # in h=1 units: h^m v^(m) = h^m (L_m u) - sum_mp Jhat_mp T[m,mp]  where Jhat_mp=h^mp [u^(mp)]  and T from unit-h samples
        Jlin=[]; Vlin=[]  # Jhat = Gj u
        for i in range(2):
            D=np.diag(rm[i]-1.0); T=Tm[i]
            Lu=np.array([h**(m+1)*rows[i][m] for m in range(mm)])     # h^m L_m u rows
            Gj=np.linalg.solve(np.eye(mm)+D @ T, D @ Lu)
            Jlin.append(Gj); Vlin.append(Lu-T @ Gj)
        z_u=Z.copy()
        for i in range(2):
            for m in range(1,mm+1):
                cm=np.zeros(6); cm[m]=1.0
                Cm=self.Cvec(i,cm); z_u=z_u+np.outer(Ainv @ Cm,Jlin[i][m-1])
        Dg=np.diag(self.mu/self.rho/h**2)
        self.Kmat=Dg @ z_u[1::2,:]
        # pieces for L = L0 + sum_i F_i A_i^{-1} G_i
        self.L0=Dg @ Z[1::2,:]
        self.pieces=[]
        for i in range(2):
            D=np.diag(rm[i]-1.0); T=Tm[i]; mm_=mm
            Lu=np.array([h**(m+1)*rows[i][m] for m in range(mm_)])
            Ai=np.eye(mm_)+D @ T; Gi=D @ Lu
            Fi=np.column_stack([ (Dg @ (Ainv @ self.Cvec(i,np.eye(6)[m]))[1::2]) for m in range(1,mm_+1)])
            self.pieces.append((Fi,Ai,Gi))
        self.Jlin=Jlin; self.Vlin=Vlin
        self.V0=[self._L0[i]-sum(self._T0[(i,mp)]*Jlin[i][mp-1] for mp in range(1,mm+1)) for i in range(2)]
    def matrix(self): return self.Kmat,1.0
def maxratio(M):
    ev=np.linalg.eigvals(M.Kmat); return ev.real.max()/np.abs(ev).max()
if __name__=="__main__":
    for mm in (2,3,5):
        for N in (32,64,128):
            M=Alpha(N,2.0,3.0,0.37,0.62,mmax=mm); ev=np.sort(np.linalg.eigvals(M.Kmat).real)[::-1]
            fl=-np.array(floquet(1.0,1.0,2.0,3.0,M.s[0]+1-M.s[1],M.s[1]-M.s[0],nev=5))
            print("mmax=%d N=%d: lambda %s | exact %s | err(l2..l4) %s"%(mm,N,np.round(ev[:5],3),np.round(fl[:5],3),np.round(ev[1:4]-fl[:3],5)),flush=True)
