import sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from m1 import *
from numpy.polynomial import polynomial as Po
import math
def ders(kmax,x0):   # A+Bf の Taylor 係数を複素の円の FFT で
    n=256;r=.1;z=x0+r*np.exp(2j*np.pi*np.arange(n)/n)
    f=np.exp(np.sin(tp*z))+np.exp(.7*np.cos(tp*z+1));c=np.fft.fft(f)/n
    return [(c[k]/r**k).real for k in range(kmax+1)]
for mesh in("uni","nonuni"):
    r=np.array([1,1.5,.7]) if mesh=="nonuni" else np.ones(3)
    for ty in range(3):
        N=192;j0=96+ty;wd=np.tile(r,N//3);b=np.concatenate([[0],np.cumsum(wd/wd.sum())[:-1]]);s=Sp(N,b,14)
        M=s.space([3]*N);sm=[3]*N;sm[j0]=2;Z=s.space(sm);C=Z-M @ (M.T @ Z);U,S,_=np.linalg.svd(C,full_matrices=False);psi=U[:,0]
        c=[psi @ s.load(lambda x:((x-b[j0])*N)**k)*np.sqrt(N) for k in range(8)]
        # 192 の対応する点
        N2=192;wd=np.tile(r,N2//3);b2=np.concatenate([[0],np.cumsum(wd/wd.sum())[:-1]]);x0=b2[N2//4+ty];d=ders(7,x0);h=1/N2
        t=[h**(k+.5)*d[k]*c[k] for k in(5,6,7)]
        s2=Sp(N2,b2,10);M2=s2.space([3]*N2);sm=[3]*N2;sm[N2//4+ty]=2;Z2=s2.space(sm);y=Z2 @ (Z2.T @ s2.load(lambda x:A(x)+Bf(x)));q=np.linalg.norm(y-M2 @ (M2.T @ y))
        print(mesh,"型",ty,"低い積率",f"{max(abs(np.array(c[:5]))):.0e}","c5 %.3e c6 %.3e"%(c[5],c[6]),"項",*[f"{a:.2e}" for a in t],"和 %.3e 実 %.3e"%(abs(sum(t)),q),flush=True)
