"""E: Galerkin viscosity  int mu phi' phi'  on the transport state V_h^Gamma (CCD-jet quintic Hermite + localized interface functions chi_k, k=1..m)
(note 179/181: 'CCD reconstruction Galerkin'; NOT the plain 2-unknown CCD solve). Uses the library-CCD ring D (tmpx/s3 Ring) and direct chi_hat (cancellation-free)."""
import sys, os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','s3')); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','cmp5'))
import numpy as np
from math import factorial
import s3
from s3 import Ring, Hs, quad
import cmp5
from cmp5 import mu_of, Uint, LAMBDA
QD=np.array([1,20,48,20,1])/90.0; Z1D=np.array([-1/20,-2/5,0,2/5,1/20]); Z2D=np.array([11/60,4/15,-9/10,4/15,11/60])
def dHs(t):
    return np.array([-30*t**2+60*t**3-30*t**4, 1-18*t**2+32*t**3-15*t**4, t-4.5*t**2+6*t**3-2.5*t**4,
                     30*t**2-60*t**3+30*t**4, -12*t**2+28*t**3-15*t**4, 1.5*t**2-4*t**3+2.5*t**4])
def a_k(k,d):
    v=d**k/factorial(k)
    if k>=2: v-=4/15*d**(k-2)/factorial(k-2)
    if k>=4: v+=17/450*d**(k-4)/factorial(k-4)
    return v
class VG:
    def __init__(self,N,m,ints):
        self.N=N;self.h=1.0/N;self.m=m;self.ints=list(ints);self.ring=Ring(N);self.nd=N+m*len(ints)
    def eval(self,x,deriv=False):
        """returns (Phi, dPhi) at points x (no point may sit on a breakpoint)"""
        x=np.asarray(x)%1.0; N=self.N; h=self.h; nq=len(x)
        xs=x*N; e=np.minimum(np.floor(xs).astype(int),N-1); t=xs-e
        H=np.array([Hs(tt) for tt in t]); dH=np.array([dHs(tt) for tt in t])*N
        D=self.ring.D
        P=np.einsum('qa,qaj->qj',H,D[e]); dP=np.einsum('qa,qaj->qj',dH,D[e])
        cols=[P]; dcols=[dP]
        for s in self.ints:
            sN=float(s)*N; kc=int(round(sN))-1 if abs(sN-round(sN))<1e-9 else int(np.floor(sN))
            support=[(kc+d)%N for d in range(-2,3)]
            for k in range(1,self.m+1):
                col=np.zeros(nq); dcol=np.zeros(nq); cache={}
                def dat(j):
                    if j in cache: return cache[j]
                    cs=np.zeros(5)
                    for q,off in enumerate(range(-2,3)):
                        ii=j+off; dd=((ii/N-float(s))%1.0)*N
                        cs[q]=a_k(k,dd) if dd<N/2 else 0.0
                    cache[j]=(QD @ cs,Z1D @ cs,Z2D @ cs); return cache[j]
                for q in range(nq):
                    ee=int(e[q])
                    if ee not in support: continue
                    d0=dat(ee); d1=dat((ee+1)%N if False else ee+1)
                    herm=H[q,0]*d0[0]+H[q,1]*d0[1]+H[q,2]*d0[2]+H[q,3]*d1[0]+H[q,4]*d1[1]+H[q,5]*d1[2]
                    dherm=dH[q,0]*d0[0]+dH[q,1]*d0[1]+dH[q,2]*d0[2]+dH[q,3]*d1[0]+dH[q,4]*d1[1]+dH[q,5]*d1[2]
                    dx=((float(x[q])-float(s))%1.0)*N
                    Tt=dx**k/factorial(k) if dx<N/2 else 0.0
                    dTt=N*dx**(k-1)/factorial(k-1) if dx<N/2 else 0.0
                    col[q]=h**k*(Tt-herm); dcol[q]=h**k*(dTt-dherm)
                cols.append(col[:,None]); dcols.append(dcol[:,None])
        return np.hstack(cols),np.hstack(dcols)
    def breaks(self):
        return np.concatenate([np.arange(self.N)*self.h,np.array(self.ints)])
