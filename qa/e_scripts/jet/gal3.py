"""E: Galerkin viscosity on V = span{phi_j (quintic Hermite from jets of scheme S)} + span{b_k membrane modes} with chi_k=b_k-I_h b_k.
Jet source S in {CCD, Pade6 (separate compact 1st/2nd), Exp6 (7-point explicit)}; everything else identical. NOT plain 2-unknown CCD for Pade/Exp."""
import sys, os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','gb')); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','cmp5')); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','gal')); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','s3'))
import numpy as np
from gb import SCH
import cmp5
from cmp5 import mu_of, LAMBDA
from s3 import Hs, quad
from gal import dHs
def jets(N,scheme):
    th=2*np.pi*np.arange(N)/N; k1,k2=SCH[scheme](th)
    Z1=np.zeros((N,N)); Z2=np.zeros((N,N)); idx=np.arange(N)
    d=(idx[:,None]-idx[None,:])%N
    c1=np.fft.ifft(1j*k1).real; c2=np.fft.ifft(-k2).real
    return c1[d],c2[d]
def bfun(k,xi):
    xi=xi%1.0
    if k==1: return xi*(1-xi)/2
    if k==2: return xi*(1-xi)*(xi-0.5)/6
    if k==3: return -xi**2*(1-xi)**2/24
def dbfun(k,xi):
    xi=xi%1.0
    if k==1: return (1-2*xi)/2
    if k==2: return (-3*xi**2+3*xi-0.5)/6
    if k==3: return -(2*xi-6*xi**2+4*xi**3)/24
class VS:
    def __init__(self,N,m,ints,scheme):
        self.N=N;self.h=1.0/N;self.m=m;self.ints=list(ints);self.scheme=scheme
        Z1,Z2=jets(N,scheme)
        D=np.zeros((N,6,N))
        for e in range(N):
            ep=(e+1)%N; D[e,0,e]+=1; D[e,1]=Z1[e]; D[e,2]=Z2[e]; D[e,3,ep]+=1; D[e,4]=Z1[ep]; D[e,5]=Z2[ep]
        self.D=D; self.nd=N+m*len(ints)
        nodes=np.arange(N)*self.h
        self.bn=[[bfun(k,nodes-s) for k in range(1,m+1)] for s in self.ints]
    def eval(self,x):
        x=np.asarray(x)%1.0; N=self.N; xs=x*N; e=np.minimum(np.floor(xs).astype(int),N-1); t=xs-e
        H=np.array([Hs(tt) for tt in t]); dH=np.array([dHs(tt) for tt in t])*N
        P=np.einsum('qa,qaj->qj',H,self.D[e]); dP=np.einsum('qa,qaj->qj',dH,self.D[e])
        cols=[P];dcols=[dP]
        for i,s in enumerate(self.ints):
            for k in range(1,self.m+1):
                cols.append((bfun(k,x-s)-P @ self.bn[i][k-1])[:,None]); dcols.append((dbfun(k,x-s)-dP @ self.bn[i][k-1])[:,None])
        return np.hstack(cols),np.hstack(dcols)
    def breaks(self): return np.concatenate([np.arange(self.N)*self.h,np.array(self.ints)])
def tau_ex(test,xif):
    if test==1: return np.ones_like(xif)
    if test==2: return np.cos(4*np.pi*xif)
    return np.sin(4*np.pi*xif)+np.cos(4*np.pi*xif)
def solve(N,scheme,test,m=3,al=0.25):
    h=1.0/N; ints=(al*h,al*h+0.5); V=VS(N,m,ints,scheme)
    xq,wq=quad(V.breaks()); P,dP=V.eval(xq); xi=(xq-al*h)%1.0; mu=mu_of(xi)
    K=(dP*(mu*wq)[:,None]).T @ dP
    cs=cmp5.Case(N,al); u_ex=cmp5.exact(cs,test)[0]
    if test==1: rhs=-LAMBDA*((dP*(mu*wq)[:,None]).sum(0))
    else:
        fq=4*np.pi*np.sin(4*np.pi*xi) if test==2 else -4*np.pi*np.cos(4*np.pi*xi)+4*np.pi*np.sin(4*np.pi*xi)
        rhs=(P*(wq*fq)[:,None]).sum(0)
    xn=np.arange(N)*h; Pn,_=V.eval(xn+1e-12*h); rowc=Pn.mean(0); nd=V.nd
    A=np.zeros((nd+1,nd+1)); A[:nd,:nd]=K; A[:nd,nd]=rowc; A[nd,:nd]=rowc
    c=np.linalg.solve(A,np.concatenate([rhs,[0.0]]))[:nd]
    uh=Pn @ c; e=np.abs((uh-uh.mean())-(u_ex-u_ex.mean()))
    near=np.zeros(N,bool)
    for c0 in (0,1,N//2,N//2+1):
        for k in range(-3,4): near[(c0+k)%N]=True
    xf=(np.arange(N)+0.5)*h; Pf,dPf=V.eval(xf); xif=(xf-al*h)%1.0
    tau=mu_of(xif)*(dPf @ c)+(mu_of(xif)*LAMBDA if test==1 else 0.0); ds=np.abs(tau-tau_ex(test,xif))
    nearf=np.zeros(N,bool)
    for c0 in (0,N//2):
        for k in range(-3,4): nearf[(c0+k)%N]=True
    return dict(E=float(e.max()),E_near=float(e[near].max()),E_far=float(e[~near].max()),S_near=float(ds[nearf].max()),S_far=float(ds[~nearf].max()),umax=float(np.abs(u_ex-u_ex.mean()).max()))
