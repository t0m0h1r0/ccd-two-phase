"""VG with consistent handling of an interface that coincides with a node (|s*N - round| < 1e-12 -> snapped to the node, right view:
cell index kc = floor(s*N), node classification by signed distance d_i with d_i>0 strictly 'right of s'). Original VG.eval classified the
node by (ii/N - s)%1 (sign noise) while snapping kc to the left cell: inconsistent for s at or just above a node."""
import sys
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','gal')); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','s3'))
import numpy as np
from math import factorial
from gal import VG, QD, Z1D, Z2D, a_k, dHs
from s3 import Hs
SNAP=1e-12
class VGfix(VG):
    def eval(self,x):
        x=np.asarray(x)%1.0; N=self.N; h=self.h; nq=len(x)
        xs=x*N; e=np.minimum(np.floor(xs).astype(int),N-1); t=xs-e
        H=np.array([Hs(tt) for tt in t]); dH=np.array([dHs(tt) for tt in t])*N
        D=self.ring.D
        P=np.einsum('qa,qaj->qj',H,D[e]); dP=np.einsum('qa,qaj->qj',dH,D[e])
        cols=[P]; dcols=[dP]
        for s in self.ints:
            sN=(float(s)*N)%N; r=round(sN)
            if abs(sN-r)<SNAP: sN=float(r%N if r!=N else 0) if False else float(r)   # snap to the node
            s_eff=(sN/N)%1.0
            kc=int(np.floor(sN))%N
            support=[(kc+d)%N for d in range(-2,3)]
            for k in range(1,self.m+1):
                col=np.zeros(nq); dcol=np.zeros(nq); cache={}
                def dat(j):
                    if j in cache: return cache[j]
                    cs=np.zeros(5)
                    for q,off in enumerate(range(-2,3)):
                        ii=j+off; dist=((ii-sN+N/2)%N)-N/2      # signed distance of node ii to s, in (-N/2,N/2]
                        cs[q]=a_k(k,dist) if dist>0 else 0.0     # strictly right of s
                    cache[j]=(QD @ cs,Z1D @ cs,Z2D @ cs); return cache[j]
                for q in range(nq):
                    ee=int(e[q])
                    if ee not in support: continue
                    d0=dat(ee); d1=dat((ee+1))
                    herm=H[q,0]*d0[0]+H[q,1]*d0[1]+H[q,2]*d0[2]+H[q,3]*d1[0]+H[q,4]*d1[1]+H[q,5]*d1[2]
                    dherm=dH[q,0]*d0[0]+dH[q,1]*d0[1]+dH[q,2]*d0[2]+dH[q,3]*d1[0]+dH[q,4]*d1[1]+dH[q,5]*d1[2]
                    dx=((float(x[q])-s_eff)%1.0)*N
                    Tt=dx**k/factorial(k) if dx<N/2 else 0.0
                    dTt=N*dx**(k-1)/factorial(k-1) if dx<N/2 else 0.0
                    col[q]=h**k*(Tt-herm); dcol[q]=h**k*(dTt-dherm)
                cols.append(col[:,None]); dcols.append(dcol[:,None])
        return np.hstack(cols),np.hstack(dcols)
