import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("MKL_NUM_THREADS","1")
import numpy as np, time, sys
import s3, s3loc, s3qr
from s3 import *
from math import factorial
QD=np.array([1,20,48,20,1])/90.0; Z1D=np.array([-1/20,-2/5,0,2/5,1/20]); Z2D=np.array([11/60,4/15,-9/10,4/15,11/60])
def Hd(t):
    return np.array([1-10*t**3+15*t**4-6*t**5, t-6*t**3+8*t**4-3*t**5, t**2/2-1.5*t**3+1.5*t**4-t**5/2,
                     10*t**3-15*t**4+6*t**5, -4*t**3+7*t**4-3*t**5, t**3/2-t**4+t**5/2])
def a_k(k,d):      # (L_h T_k)(x_j)/h^k for a node with d=(x_j-s)/h >= 0 (right of s)
    v=d**k/factorial(k)
    if k>=2: v-=4/15*d**(k-2)/factorial(k-2)
    if k>=4: v+=17/450*d**(k-4)/factorial(k-4)
    return v
BCd={1:(0.0,0.5,-0.5),2:(0.0,-1/12,1/4,-1/6),3:(0.0,0.0,-1/24,1/12,-1/24)}
class Space3(Space):
    mode="direct"
    def eval(self,x):
        x=np.asarray(x)%1.0; P=self.ccd(x); cols=[P]; N=self.N; h=1.0/N
        e_of=np.minimum(np.floor(x*N).astype(int),N-1)
        for i,s in enumerate(self.ints):
            sN=float(s)*N; kc=int(round(sN))-1 if abs(sN-round(sN))<1e-9 else int(np.floor(sN))
            support=[(kc+d)%N for d in range(-2,3)]
            for k in range(1,self.m+1):
                col=np.zeros(len(x)); cache={}
                def dat(j):
                    if j in cache: return cache[j]
                    cs=np.zeros(5)
                    for q,off in enumerate(range(-2,3)):
                        ii=j+off
                        if self.mode=="direct":
                            dd=((ii/N-float(s))%1.0)*N                      # (x_i - s)/h, in [0,N)
                            # right node: x_i>=s (mod 1 representative with xi in [0,1) means right of s); left nodes have xi near 1
                            right = (dd < N/2)                            # nodes within the support are |d|<=3
                            cs[q]=a_k(k,dd) if right else 0.0
                        else:
                            xi=(ii/N-float(s))%1.0
                            c=BCd[k]; pb=sum(cf*xi**n for n,cf in enumerate(c))
                            d2=sum(n*(n-1)*cf*xi**(n-2) for n,cf in enumerate(c) if n>=2); d4=sum(n*(n-1)*(n-2)*(n-3)*cf*xi**(n-4) for n,cf in enumerate(c) if n>=4)
                            cs[q]=pb-4/15*h**2*d2+17/450*h**4*d4
                    cache[j]=(QD @ cs,Z1D @ cs,Z2D @ cs); return cache[j]
                for q,xq in enumerate(x):
                    e=int(e_of[q])
                    if e not in support: continue
                    t=float(xq)*N-e; d0=dat(e); d1=dat(e+1); Hh=Hd(t)
                    herm=Hh[0]*d0[0]+Hh[1]*d0[1]+Hh[2]*d0[2]+Hh[3]*d1[0]+Hh[4]*d1[1]+Hh[5]*d1[2]
                    if self.mode=="direct":
                        dx=((float(xq)-float(s))%1.0)*N
                        Tt=(dx**k/factorial(k)) if dx<N/2 else 0.0
                        col[q]=(1.0 if getattr(self,'dimless',False) else h**k)*(Tt-herm)
                    else:
                        xi=(float(xq)-float(s))%1.0; c=BCd[k]; col[q]=sum(cf*xi**n for n,cf in enumerate(c))-herm
                cols.append(col[:,None])
        return np.hstack(cols)
class Space3n(Space3): mode="naive"
class Space3d(Space3): dimless=True
if __name__=="__main__":
    N=int(sys.argv[1]); m=int(sys.argv[2])
    ints=(0.237,0.726)
    res={}
    for name,SP in (("mp40",s3loc.Space2),("direct",Space3),("naive",Space3n)):
        s3qr.Space=SP; t0=time.time()
        o=s3qr.run_qr(N,m,ints,1000.0,0.4,field="X",scale=False); o['time']=time.time()-t0; res[name]=o
        print("%-6s N=%d m=%d: Linf=%.5e G_T-1=%.2e gmax-1=%.2e dmom=%.1e maxdev(const n/a) time=%.1fs"%(name,N,m,o['Linf'],o['G_T']-1,o['gmax']-1,o['dmom'],o['time']),flush=True)
    for name in ("direct","naive"):
        d=np.abs(res[name]['uf']-res['mp40']['uf']).max()/np.abs(res['mp40']['uf']).max()
        print("  %s vs mp40: max|u_h diff|/max|u_h| = %.2e ; Linf ratio %.6f"%(name,d,res[name]['Linf']/res['mp40']['Linf']))
