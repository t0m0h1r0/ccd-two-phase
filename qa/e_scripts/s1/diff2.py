import numpy as np
from math import factorial
from jump import R1,R2,assemble
from lg import hermite_deriv
C5=[0.5,0.754164,-1.573345,-1.248256,3.445729,-1.378292]   # Lg(alpha) (E's own fit, 7793182451)
def Lg_poly(a): return sum(c*a**i for i,c in enumerate(C5))
def lagrange_weights(nodes,x):
    w=[]
    for n in nodes:
        w.append(np.prod([(x-m)/(n-m) for m in nodes if m!=n]))
    return np.array(w)
class Model:
    def __init__(self,N,rhoB,muB,th1,th2,rhoA=1.0,muA=1.0,k1=None,k2=None,close="a"):
        self.N=N; h=1.0/N; self.h=h
        k1=N//4 if k1 is None else k1; k2=k1+N//2 if k2 is None else k2
        self.s=[(k1+th1)*h,(k2+th2)*h]; self.k=[k1,k2]; self.al=[th1,th2]
        x=np.arange(N)*h
        inB=(x>=self.s[0]-1e-14*0)&(x<self.s[1])
        # node right of s counts right:  x_j >= s  -> right
        inB=np.array([(self.s[0]<=xx)&(xx<self.s[1]) for xx in x])
        self.rho=np.where(inB,rhoB,rhoA); self.mu=np.where(inB,muB,muA)
        self.rA,self.mA,self.rB,self.mB=rhoA,muA,rhoB,muB
        self.A,self.Bm=assemble(N)
        self.Ainv=np.linalg.inv(self.A)
        # left/right phase of each interface: iface1: left A right B ; iface2: left B right A
        self.kk=[muA/muB-1.0, muB/muA-1.0]
        self.jrho=[rhoB/muB-rhoA/muA, rhoA/muA-rhoB/muB]    # [rho/mu] right-left
        self.close=close
        self._build()
    def Lrow(self,i):
        """L u at s_i : plain periodic CCD z=-A^-1 B u ; quintic Hermite on [x_k,x_{k+1}] derivative at s ; returns row vector (d/dx u at s)"""
        N,h=self.N,self.h; k=self.k[i]; a=self.al[i]
        Z=-self.Ainv @ self.Bm      # z = Z u  (z1=h u', z2=h^2 u'')
        row=np.zeros(N)
        # derivative of hermite wrt data: basis derivative at t=a ; data (u,z1/h,z2/h^2)
        t=a; L=h
        dH=np.array([-30*t**2+60*t**3-30*t**4, 1-18*t**2+32*t**3-15*t**4, t-4.5*t**2+6*t**3-2.5*t**4, 30*t**2-60*t**3+30*t**4, -12*t**2+28*t**3-15*t**4, 1.5*t**2-4*t**3+2.5*t**4])/L
        k1=(k+1)%N
        # data vector d = [u_k, L u'_k, L^2 u''_k, u_{k+1}, L u'_{k+1}, L^2 u''_{k+1}]; L u' = z1 (h=L), L^2 u'' = z2
        for pos,(node,off) in enumerate(((k,0),(k1,3))):
            e=np.zeros(N); e[node]=1.0
            row+=dH[off]*e
            row+=dH[off+1]*Z[2*node,:]
            row+=dH[off+2]*Z[2*node+1,:]
        return row
    def Cvec(self,i,Jh):
        """C_Gamma contribution (length 2N) of interface i for jumps Jh[m]=h^m [u^(m)] (m=0..5)"""
        N,h=self.N,self.h; s=self.s[i]; C=np.zeros(2*N)
        Tk=[Jh[m]/(h**m*factorial(m)) for m in range(len(Jh))]
        P=np.polynomial.polynomial
        for ii in range(N):
            xi=ii*h
            for sh in (-1.0,0.0,1.0):
                ss=s+sh
                if abs(xi-ss)>2*h: continue
                for l in (-1,1):
                    xl=(ii+l)*h if True else 0
                    # unwrapped positions relative to ss: node ii at xi (may be wrapped copy): use xi+ (ii+l) distinct handled by sh loop
                    if ((xi>=ss)!=(xl>=ss)):
                        dx=xl-ss
                        Dv=P.polyval(dx,Tk); D1=P.polyval(dx,P.polyder(Tk,1))*h; D2=P.polyval(dx,P.polyder(Tk,2))*h*h
                        sign=1.0 if xi<ss else -1.0
                        C[2*ii]+=sign*(R1[l][0]*Dv+R1[l][1]*D1+R1[l][2]*D2)
                        C[2*ii+1]+=sign*(R2[l][0]*Dv+R2[l][1]*D1+R2[l][2]*D2)
        return C
    def _build(self):
        N,h=self.N,self.h
        Ainv=self.Ainv
        # response of z to unit jump J1 (=h*lambda) and J2 at each interface
        self.Cz1=[];self.Cz2=[]
        for i in range(2):
            e1=self.Cvec(i,[0,1.0,0,0,0,0]); e2=self.Cvec(i,[0,0,1.0,0,0,0])
            self.Cz1.append(Ainv @ e1); self.Cz2.append(Ainv @ e2)
        Z=-Ainv @ self.Bm           # plain z = Z u
        Lr=[self.Lrow(i) for i in range(2)]
        lam_row=[self.kk[i]/(1+self.kk[i]*Lg_poly(self.al[i]))*Lr[i] for i in range(2)]   # lambda_i = row . u
        # z2 part of u: z = Z u + sum_i (J1_i*Cz1_i + J2_i*Cz2_i), J1_i=h*lambda_i
        z2_u=Z[1::2,:].copy()
        for i in range(2): z2_u+=np.outer(self.Cz1[i][1::2],h*lam_row[i])
        K0=np.diag(self.mu/self.rho/h**2) @ z2_u               # udot without the J2 part
        E=np.column_stack([ (self.mu/self.rho/h**2)*self.Cz2[i][1::2] for i in range(2)])   # response to unit J2_i
        W=[]
        for i in range(2):
            k=self.k[i]; nodes=list(range(k-2,k+4)); w=lagrange_weights(nodes,k+self.al[i]); row=np.zeros(N)
            for n,ww in zip(nodes,w): row[n%N]+=ww
            W.append(row)
        self.K0,self.E,self.Wm=K0,E,np.array(W)
        self.Q=np.diag([h**2*self.jrho[0],h**2*self.jrho[1]])
    def matrix(self):
        N=self.N
        if self.close=="a":
            I=np.eye(N); 
            Mx=I-self.E @ self.Q @ self.Wm      # udot = K0 u + E Q W udot
            return np.linalg.solve(Mx,self.K0), np.linalg.det(Mx)
        else:  # explicit lagged: use J2 from udot of K0 only
            return self.K0+self.E @ self.Q @ self.Wm @ self.K0, 1.0
def floquet(rhoA,muA,rhoB,muB,lA,lB,nev=4):
    from numpy import cos,sin,sqrt
    def f(nu):
        T=np.eye(2)
        for (rho,mu,l) in ((rhoA,muA,lA),(rhoB,muB,lB)):
            k=np.sqrt(rho*nu/mu); c,s_=np.cos(k*l),np.sin(k*l)
            T=np.array([[c,s_/(mu*k)],[-mu*k*s_,c]]) @ T
        return 2-np.trace(T)
    xs=np.linspace(1e-6,3000,300001); fv=np.array([f(v) for v in xs])
    roots=[]
    for i in range(len(xs)-1):
        if fv[i]*fv[i+1]<0:
            a,b=xs[i],xs[i+1]
            for _ in range(60):
                m=(a+b)/2
                if f(a)*f(m)<=0: b=m
                else: a=m
            roots.append((a+b)/2)
            if len(roots)>=nev: break
    return roots
if __name__=="__main__":
    # known answer 1: no interface effect (equal properties)
    for N in (32,64,128):
        M=Model(N,1.0,1.0,0.37,0.62); Mat,_=M.matrix(); ev=np.sort(np.linalg.eigvals(Mat).real)[::-1]
        print("equal props N=%d: top eigenvalues %s  (exact -(2 pi k)^2: %.3f %.3f)"%(N,np.round(ev[:3],3),-(2*np.pi)**2,-(4*np.pi)**2))
    # known answer 2: two-layer Floquet, rho_B=2 mu_B=3, layers 1/2 each
    for close in ("a","lag"):
      for N in (32,64,128):
        M=Model(N,2.0,3.0,0.37,0.62,close=close); Mat,det=M.matrix(); ev=np.linalg.eigvals(Mat)
        evs=np.sort(ev.real)[::-1]
        fl=floquet(1.0,1.0,2.0,3.0,M.s[1]*0+ (M.s[0]+1-M.s[1]) , M.s[1]-M.s[0])
        print("close=%s N=%d: lambda top %s ; exact Floquet -nu: %s ; max Re/|.|max=%.2e"%(close,N,np.round(evs[:3],3),np.round(-np.array(fl[:3]),3),evs[0]/np.abs(ev).max()))
