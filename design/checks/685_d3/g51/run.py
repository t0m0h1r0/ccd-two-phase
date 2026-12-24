import numpy as np
from mpmath import mp, mpf, sin, pi, sqrt, log
mp.dps=60
def ph(x,m,al): # B-spline of order m(symbol zero m), times (1+al x^2)
    if x==0: return mpf(1)
    return (2*sin(x/2)/x)**m*(1+al*x*x)
L=400
def sums(th,m,al):
    S=[mpf(0)]*4
    A=[mpf(0)]*3
    for l in range(-L,L+1):
        if l==0: continue
        x=th+2*pi*l; p=ph(x,m,al)**2
        A[0]+=x**2*p; A[1]+=x**3*p; A[2]+=x**4*p
    p0=ph(th,m,al)**2
    return p0,A
C=mpf(-1)/60
fam={'B3':(4,0),'B4':(5,0),'B5':(6,0),'CCD':(6,C),'-.025':(6,mpf(-25)/1000)}
val={}
for nme,(m,al) in fam.items():
    r=[]
    for th in (mpf(1)/4,mpf(1)/8,mpf(1)/16):
        p0,A=sums(th,m,al)
        dist=sqrt(A[2]/(th**4*p0+A[2]))
        M=th**2*p0+A[0]
        ev=(A[2]-th**2*A[0])/M/th**2
        di=(A[1]-th*A[0])/M/th
        r.append((dist,abs(ev),abs(di)))
    sl=[[float(log(r[i][j]/r[i+1][j])/log(2)) for i in range(2)] for j in range(3)]
    val[nme]=r[-1]; print(nme,'T1',sl[0],'T3',sl[1],'T4',sl[2])
for n in ('CCD','-.025'): print(n,'/B5',[float(val[n][j]/val['B5'][j]) for j in range(3)])
# T2: v= sum c_j b(x-j), b with jump in k-th derivative ; error of midpoint-type: int over cells after moving folds
from numpy.polynomial import polynomial as P
def bspl(d,x):
    # cardinal B-spline degree d centred, C^{d-1}
    from math import comb,factorial
    s=0
    for i in range(d+2):
        t=x+(d+1)/2-i; s=s+(-1)**i*comb(d+1,i)*np.where(t>0,t,0)**d/factorial(d)
    return s
g,w=np.polynomial.legendre.leggauss(8)
N=16; rng=np.random.default_rng(1); c=rng.standard_normal(N)
def v(x,d):
    s=0
    for j in range(-6,N+7): s=s+c[j%N]*bspl(d,x-j-(0 if d%2 else .5))
    return s
# velocity degree d=k (B-spline of degree k has jump in k-th derivative)
for k in (1,2,4):
    out=[]
    for D in (.012,.006,.003,.0015):
        # nodes moved by area-neutral shift a(x)=D(1+.5cos(2 pi x/N)): quadrature on fixed cells of v(x+a)^2 * jac vs exact
        ex=qu=0
        q1=2*np.pi/N
        for K in range(N):
            x=K+.5+g/2
            y=x+D*(1+.5*np.cos(q1*x)); J=1-D*.5*q1*np.sin(q1*x)
            qu+=np.sum(w/2*v(y,k)**2*J)
            ex+=np.sum(w/2*v(x,k)**2)
        out.append(abs(qu-ex))
    print('T2 k',k,[f'{o:.2e}' for o in out],[round(float(np.log2(out[i]/out[i+1])),2) for i in range(3)])
