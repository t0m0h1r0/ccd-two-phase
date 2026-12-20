"""E A1: Galerkin viscosity Gal(m) on V_h^Gamma in extended precision (mpmath), test 1 (constant stress) and others. Same construction as tmpx/gal/gal.py."""
import sys, numpy as np, mpmath as mp
from math import factorial
mp.mp.dps=40
def setdps(d): mp.mp.dps=d
def gauss6():
    x,w=np.polynomial.legendre.leggauss(6); xs=[];ws=[]
    for xi,wi in zip(x,w):
        r=mp.mpf(float(xi))
        for _ in range(8):        # Newton on P6
            p=mp.legendre(6,r); dp=(6*(r*p-mp.legendre(5,r)))/(r*r-1); r=r-p/dp
        dp=(6*(r*mp.legendre(6,r)-mp.legendre(5,r)))/(r*r-1)
        xs.append((r+1)/2); ws.append(1/((1-r*r)*dp*dp))   # weights on [0,1] : 2/((1-r^2)dp^2)/2
    return xs,ws
def Hm(t):
    return [1-10*t**3+15*t**4-6*t**5, t-6*t**3+8*t**4-3*t**5, t**2/2-mp.mpf(3)/2*t**3+mp.mpf(3)/2*t**4-t**5/2,
            10*t**3-15*t**4+6*t**5, -4*t**3+7*t**4-3*t**5, t**3/2-t**4+t**5/2]
def dHm(t):
    return [-30*t**2+60*t**3-30*t**4, 1-18*t**2+32*t**3-15*t**4, t-mp.mpf(9)/2*t**2+6*t**3-mp.mpf(5)/2*t**4,
            30*t**2-60*t**3+30*t**4, -12*t**2+28*t**3-15*t**4, mp.mpf(3)/2*t**2-4*t**3+mp.mpf(5)/2*t**4]
QS=[mp.mpf(v)/90 for v in (1,20,48,20,1)]
Z1S=[mp.mpf(-1)/20,mp.mpf(-2)/5,mp.mpf(0),mp.mpf(2)/5,mp.mpf(1)/20]
Z2S=[mp.mpf(11)/60,mp.mpf(4)/15,mp.mpf(-9)/10,mp.mpf(4)/15,mp.mpf(11)/60]
def a_k(k,d):
    v=d**k/factorial(k)
    if k>=2: v-=mp.mpf(4)/15*d**(k-2)/factorial(k-2)
    if k>=4: v+=mp.mpf(17)/450*d**(k-4)/factorial(k-4)
    return v
def ring_kernels(N):
    """c1[d],c2[d]: z1_e=sum_j c1[(e-j)%N] u_j , z2 likewise (periodic uniform CCD library rows)"""
    c1=[mp.mpf(0)]*N; c2=[mp.mpf(0)]*N; g1=[];g2=[]
    for k in range(N):
        th=2*mp.pi*k/N; c=mp.cos(th); s=mp.sin(th); I=mp.mpc(0,1)
        a11=1+7*c/8; a12=-I*s/8; a21=9*I*s/4; a22=1-c/4; r1=15*I*s/8; r2=6*(c-1)
        det=a11*a22-a12*a21
        g1.append((r1*a22-a12*r2)/det); g2.append((a11*r2-a21*r1)/det)
    for d in range(N):
        c1[d]=sum(g1[k]*mp.expjpi(2*mp.mpf(k)*d/N) for k in range(N)).real/N
        c2[d]=sum(g2[k]*mp.expjpi(2*mp.mpf(k)*d/N) for k in range(N)).real/N
    return c1,c2
class VGm:
    def __init__(self,N,m,alpha):
        self.N=N;self.m=m;self.h=mp.mpf(1)/N; self.alpha=mp.mpf(alpha)
        self.s=[self.alpha*self.h, self.alpha*self.h+mp.mpf(1)/2]; self.nd=N+m*2
        self.c1,self.c2=ring_kernels(N)
    def point(self,e,t):
        """cell e, t in [0,1): returns (Phi,dPhi) lists length nd ; x=(e+t)h"""
        N=self.N;H=Hm(t);dH=[v*N for v in dHm(t)]
        P=[mp.mpf(0)]*self.nd; dP=[mp.mpf(0)]*self.nd
        c1,c2=self.c1,self.c2
        for j in range(N):
            d0=(e-j)%N; d1=(e+1-j)%N
            P[j]=H[1]*c1[d0]+H[2]*c2[d0]+H[4]*c1[d1]+H[5]*c2[d1]
            dP[j]=dH[1]*c1[d0]+dH[2]*c2[d0]+dH[4]*c1[d1]+dH[5]*c2[d1]
        P[e%N]+=H[0]; dP[e%N]+=dH[0]; P[(e+1)%N]+=H[3]; dP[(e+1)%N]+=dH[3]
        x=(e+t)*self.h; col=N
        for s in self.s:
            sN=s*N; kc=int(mp.floor(sN))
            support=[(kc+d)%N for d in range(-2,3)]
            for k in range(1,self.m+1):
                if e in support:
                    def dat(j):
                        cs=[]
                        for off in range(-2,3):
                            ii=j+off; dd=((mp.mpf(ii)/N-s)%1)*N
                            cs.append(a_k(k,dd) if dd<mp.mpf(N)/2 else mp.mpf(0))
                        return (sum(q*c for q,c in zip(QS,cs)),sum(q*c for q,c in zip(Z1S,cs)),sum(q*c for q,c in zip(Z2S,cs)))
                    d0=dat(e); d1=dat(e+1)
                    herm=H[0]*d0[0]+H[1]*d0[1]+H[2]*d0[2]+H[3]*d1[0]+H[4]*d1[1]+H[5]*d1[2]
                    dherm=dH[0]*d0[0]+dH[1]*d0[1]+dH[2]*d0[2]+dH[3]*d1[0]+dH[4]*d1[1]+dH[5]*d1[2]
                    dx=((x-s)%1)*N
                    Tt=dx**k/factorial(k) if dx<mp.mpf(N)/2 else mp.mpf(0)
                    dTt=N*dx**(k-1)/factorial(k-1) if dx<mp.mpf(N)/2 else mp.mpf(0)
                    P[col]=self.h**k*(Tt-herm); dP[col]=self.h**k*(dTt-dherm)
                col+=1
        return P,dP
    def pieces(self):
        N=self.N; br=sorted([mp.mpf(j)/N for j in range(N)]+self.s)+[mp.mpf(1)]
        return br
def mu_of(xi,rb): 
    y=xi%1
    return mp.mpf(1) if y<mp.mpf(1)/2 else mp.mpf(rb)
def solve_test1(N,m=3,alpha="0.25",rb=1000):
    V=VGm(N,m,alpha); gx,gw=gauss6(); br=V.pieces(); h=V.h; Lam=mp.mpf(1)/2*(1+mp.mpf(1)/rb)
    nd=V.nd; K=[[mp.mpf(0)]*nd for _ in range(nd)]; rhs=[mp.mpf(0)]*nd
    for a,b in zip(br[:-1],br[1:]):
        if b-a<mp.mpf(10)**(-mp.mp.dps+5): continue
        e=int(mp.floor(((a+b)/2)*N)); mid=(a+b)/2; mu=mu_of(mid-V.alpha*h,rb)
        for r,wq in zip(gx,gw):
            x=a+(b-a)*r; t=x*N-e; w=wq*(b-a)
            P,dP=V.point(e,t)
            for i in range(nd):
                di=dP[i]*mu*w
                if di==0: continue
                rhs[i]-=Lam*di
                Ki=K[i]
                for j in range(nd): Ki[j]+=di*dP[j]
    # nodal rows
    rowc=[mp.mpf(0)]*nd; Pn=[]
    for j in range(N):
        P,_=V.point(j,mp.mpf(0)); Pn.append(P)
        for i in range(nd): rowc[i]+=P[i]/N
    A=mp.matrix(nd+1,nd+1)
    for i in range(nd):
        for j in range(nd): A[i,j]=K[i][j]
        A[i,nd]=rowc[i]; A[nd,i]=rowc[i]
    bvec=mp.matrix(nd+1,1)
    for i in range(nd): bvec[i]=rhs[i]
    sol=mp.lu_solve(A,bvec); c=[sol[i] for i in range(nd)]
    uh=[sum(Pn[j][i]*c[i] for i in range(nd)) for j in range(N)]
    # exact periodic part of test 1 at nodes
    ue=[]
    for j in range(N):
        xi=mp.mpf(j)*h-V.alpha*h; k=int(mp.floor(xi)); y=xi-k
        v=(y if y<mp.mpf(1)/2 else mp.mpf(1)/2+(y-mp.mpf(1)/2)/rb)+k*Lam
        ue.append(v-Lam*mp.mpf(j)*h)
    mh=sum(uh)/N; me=sum(ue)/N
    E=max(abs((uh[j]-mh)-(ue[j]-me)) for j in range(N))
    return E,uh,ue,K,rowc
