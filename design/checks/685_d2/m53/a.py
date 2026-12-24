import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import polynomial as Pl
G={n:leggauss(n) for n in range(4,60)}
def err(y0,lo,hi,n,m):
    # ∫ (y-y0)_+^m p(y) の n 点の外れ（p=1..y^4 を [-1,1] に直した物）の最大 / 長さ
    g,w=G[n];y=lo+(g+1)/2*(hi-lo);W=w/2*(hi-lo)
    a=np.clip(y0,lo,hi);g2,w2=G[20];z=a+(g2+1)/2*(hi-a);Z=w2/2*(hi-a)
    return max(abs((W*np.where(y>y0,(y-y0)**m,0)*(2*y-1)**k).sum()-(Z*(z-y0)**m*(2*z-1)**k).sum()) for k in range(5))
rng=np.random.default_rng(3)
def val(N,ys,c,x0,K,m=2,npt=lambda N:12,s=1):
    d=c*1.8/N;lo,hi=(d,1) if s>0 else (0,1-d);v=0
    for x in K:
        y=(ys-(x+x0)**2/40)%1
        v=max(v,err(y,lo,hi,npt(N),m))
    return v*N**-4.
def stats(name,Ns,K,ysf,**kw):
    S=[];E=[];F=[]
    for t in range(400):
        ys=ysf();c=rng.uniform(.1,1);x0=rng.uniform(-.5,.5);s=rng.choice([-1,1]);v=np.array([val(N,ys,c,x0,K() if callable(K) else K,s=s,**kw) for N in Ns])
        S.append(min(np.log(v[i]/v[i+1])/np.log(Ns[i+1]/Ns[i]) for i in range(len(Ns)-1)));E.append(np.log(v[0]/v[-1])/np.log(Ns[-1]/Ns[0]));F+=list(v*np.array(Ns)**4.)
    S,E,F=map(np.array,(S,E,F));print(name,'最小の傾き 10/50/90%%: %.2f %.2f %.2f'%tuple(np.percentile(S,(10,50,90))),'≤1.6: %.2f ≤1.2: %.2f'%((S<=1.6).mean(),(S<=1.2).mean()),'端から端 %.2f %.2f %.2f'%tuple(np.percentile(E,(10,50,90))),'f 最大/中央 %.1f'%(F.max()/np.median(F)))
N1=(24,36,48,72);V=np.arange(-3,4)
stats('頂点 ys=.75',N1,V,lambda:.75);stats('頂点 ys 一様',N1,V,lambda:rng.uniform())
stats('内 60 個',N1,np.linspace(-20,20,60),lambda:rng.uniform())
stats('頂点 N 72..576',(72,144,288,576),V,lambda:rng.uniform())
n6=lambda N:int(np.ceil(12*(N/24)**(1/6)))
stats('C3・点を増やす',N1,V,lambda:rng.uniform(),m=3,npt=n6)
stats('C3・点を増やす 24..1536',(24,96,384,1536),V,lambda:rng.uniform(),m=3,npt=n6)
