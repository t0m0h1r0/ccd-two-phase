from mpmath import mp,mpf,log,legendre,polyroots,diff
import numpy as np
mp.dps=120
def gauss(n):
    xs=np.polynomial.legendre.leggauss(n)[0]; o=[]
    for x in xs:
        x=mpf(float(x))
        for _ in range(9):
            p0,p1=mpf(1),x
            for k in range(2,n+1): p0,p1=p1,((2*k-1)*x*p1-(k-1)*p0)/k
            d=n*(x*p1-p0)/(x*x-1); x-=p1/d
        o.append(((x+1)/2,1/((1-x*x)*d*d)))
    return o
G24,G100=gauss(24),gauss(100); K=12
def err(P,Q,a):
    f=lambda o:o**P*sum(c*o**k for k,c in enumerate(a))**(Q+1)/(Q+1)
    e=sum(w*f(x) for x,w in G100); return abs(sum(w*f(x) for x,w in G24)-e),e
pr=None
for h in(16,32,64,128,256,512):
    h=mpf(1)/h; tail=[h**(k-1)/k for k in range(2,K)]
    e,I=err(8,10,[0,0,0]+tail[1:]); rel=e/I
    ab=max(err(P,Q,[mpf(a0),mpf(a1)]+t)[0] for P in(8,13) for Q in(8,13) for a0 in(0,.1,.5) for a1 in(0,.3,-.3) if a0+a1>=0 and not(a0==.1 and a1<0) for t in(tail,[mpf(0)]+tail[1:]))
    print('h',float(h),'rel(p=7 row) %.3e'%float(rel),'window abs %.3e'%float(ab),'' if not pr else 'slopes %.2f %.2f'%(float(log(pr[0]/rel)/log(2)),float(log(pr[1]/ab)/log(2)))); pr=(rel,ab)
