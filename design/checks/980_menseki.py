# 始めの曲線（円の上の節点を通す、基底 phi=B+B''/60 の閉じた曲線）の面積から、R_A/R-1 と面積の相対の外れ。走りの記録は使わない。
import numpy as np
from math import comb
def B(x,d=0):   # 中心つき 5 次 B-spline とその微分
    from math import factorial
    s=0*x; x=np.clip(x,-3,3)
    for j in range(7): s=s+(-1)**j*comb(6,j)*np.maximum(x+3-j,0)**(5-d)/factorial(5-d)
    return np.where(np.abs(x)<3,s,0.)
f=lambda x,d=0: B(x,d)+B(x,d+2)/60
xg,wg=np.polynomial.legendre.leggauss(12)
for N in (24,36,48,60):
    n=2*N//3; k=np.arange(n); s=(k[:,None]+.5+xg/2).ravel(); w=np.tile(wg/2,n)
    per=lambda s,d: sum(f(s[:,None]-k[None,:]+m*n,d) for m in (-1,0,1))
    A=per(k*1.,0); P,D=per(s,0),per(s,1)
    for nm,e in (("S0",0),("S2",.02)):
        t=2*np.pi*k/n; z=np.exp(1j*(t+e*np.sin(2*t+.7))); c=np.linalg.solve(A,z); X,Y=P@c,D@c
        a=.5*(w*(X.conj()*Y).imag).sum()
        r=np.abs(X-(w*(X.conj()*Y).imag*X).sum()/(3*a)); RA=np.sqrt(a/np.pi)
        print(N,n,nm,"A/(pi R^2)-1=%.3e R_A/R-1=%.3e 形=%.3e"%(a/np.pi-1,RA-1,np.abs(r-RA).max()))
