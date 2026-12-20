import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1")
import numpy as np, mpmath as mp
import s3
from s3 import *
mp.mp.dps=40
QS=[mp.mpf(1)/90*v for v in (1,20,48,20,1)]
Z1S=[mp.mpf(-1)/20,mp.mpf(-2)/5,mp.mpf(0),mp.mpf(2)/5,mp.mpf(1)/20]
Z2S=[mp.mpf(11)/60,mp.mpf(4)/15,mp.mpf(-9)/10,mp.mpf(4)/15,mp.mpf(11)/60]
# b_k coefficients in xi (ascending)
BC={1:[0,mp.mpf(1)/2,-mp.mpf(1)/2],
    2:[0,-mp.mpf(1)/12,mp.mpf(1)/4,-mp.mpf(1)/6],
    3:[0,0,-mp.mpf(1)/24,mp.mpf(1)/12,-mp.mpf(1)/24]}
def pol(c,x): return mp.polyval(c[::-1],x)
def dpol(c,d):
    c=list(c)
    for _ in range(d): c=[i*c[i] for i in range(1,len(c))] or [0]
    return c
def Lb(k,xi,h):
    c=BC[k]; return pol(c,xi)-mp.mpf(4)/15*h**2*pol(dpol(c,2),xi)+mp.mpf(17)/450*h**4*pol(dpol(c,4),xi)
def Hm(t):
    t=mp.mpf(t)
    return [1-10*t**3+15*t**4-6*t**5, t-6*t**3+8*t**4-3*t**5, t**2/2-mp.mpf(3)/2*t**3+mp.mpf(3)/2*t**4-t**5/2,
            10*t**3-15*t**4+6*t**5, -4*t**3+7*t**4-3*t**5, t**3/2-t**4+t**5/2]
class Space2(Space):
    def eval(self,x):
        x=np.asarray(x)%1.0; P=self.ccd(x); cols=[P]; N=self.N; h=mp.mpf(1)/N
        e_of=np.minimum(np.floor(x*N).astype(int),N-1)
        for i,s in enumerate(self.ints):
            smp=mp.mpf(float(s)); kc=int(np.floor(float(s)*N-1e-12)) if abs(float(s)*N-round(float(s)*N))<1e-9 else int(np.floor(float(s)*N))
            if abs(float(s)*N-round(float(s)*N))<1e-9: kc=int(round(float(s)*N))-1   # node at s counts right => kink inside the element to its left
            support=[(kc+d)%N for d in range(-2,3)]
            for k in range(1,self.m+1):
                col=np.zeros(len(x))
                cache={}
                def dat(j):
                    if j in cache: return cache[j]
                    cs=[]
                    for off in range(-2,3):
                        ii=j+off; xi=(mp.mpf(ii)/N-smp)%1
                        cs.append(Lb(k,xi,h))
                    u=sum(q*c for q,c in zip(QS,cs)); z1=sum(q*c for q,c in zip(Z1S,cs)); z2=sum(q*c for q,c in zip(Z2S,cs))
                    cache[j]=(u,z1,z2); return cache[j]
                for q,xq in enumerate(x):
                    e=int(e_of[q])
                    if e not in support: continue
                    t=mp.mpf(float(xq))*N-e
                    d0=dat(e); d1=dat(e+1)
                    Hh=Hm(t); herm=Hh[0]*d0[0]+Hh[1]*d0[1]+Hh[2]*d0[2]+Hh[3]*d1[0]+Hh[4]*d1[1]+Hh[5]*d1[2]
                    xi=(mp.mpf(float(xq))-smp)%1
                    col[q]=float(pol(BC[k],xi)-herm)
                cols.append(col[:,None])
        return np.hstack(cols)
