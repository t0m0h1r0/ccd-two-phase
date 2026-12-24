import numpy as np
from a_core import *
def e1(y0,lo,hi,D,n=12):
    g,w=G[n];y=lo+(g+1)/2*(hi-lo);W=w/2*(hi-lo)
    a=min(max(y0,lo),hi);g2,w2=G[20];z=a+(g2+1)/2*(hi-a);Z=w2/2*(hi-a)
    k=np.arange(D+1)[:,None]
    return (W*np.where(y>y0,(y-y0)**2,0)*(2*y-1)**k).sum(1)-(Z*(z-y0)**2*(2*z-1)**k).sum(1)
def val2(N,ys,c,x0,mode):
    d=c*1.8/N;v=0
    for x in range(-3,4):
        y=(ys-(x+x0)**2/40)%1
        D=4 if mode=='0' else 10
        E=e1(y,0,1-d,D)
        if mode in 'bc':E=E+e1(y,1-d,1,D)
        if mode=='c':k=np.arange(D+1);E=E-E[0]*np.where(k%2==0,1/(k+1),0)
        v=max(v,abs(E).max())
    return v*N**-4.
Ns=(24,36,48,72)
for mode in '0abc':
    rng=np.random.default_rng(5);S=[]
    for t in range(400):
        p=(rng.uniform(),rng.uniform(.1,1),rng.uniform(-.5,.5));v=[val2(N,*p,mode) for N in Ns]
        S.append(min(np.log(v[i]/v[i+1])/np.log(Ns[i+1]/Ns[i]) for i in range(3)))
    S=np.array(S);print(mode,'10/50/90%%: %.2f %.2f %.2f'%tuple(np.percentile(S,(10,50,90))),'≤1.6 %.3f ≤1.2 %.3f'%((S<=1.6).mean(),(S<=1.2).mean()))
print('既知の答え: 折れが片の外なら', abs(e1(-1.,0,1,10)).max())
f=lambda a,b,s:( (b/a)**4-(b/a)**s)/((b/a)**4-1)
for a,b in ((24,36),(36,48),(48,72)):print(a,b,'下敷きの割合 傾き1.6→%.3f 1.2→%.3f'%(f(a,b,1.6),f(a,b,1.2)), '下敷き無しなら f の増え %.2f %.2f'%((b/a)**2.4,(b/a)**2.8))
