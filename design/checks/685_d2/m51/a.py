import numpy as np
def run(p,b,tb,n,y0s,smooth=False):
    g,w=np.polynomial.legendre.leggauss(n); g=(g+1)/2;w=w/2
    U,V=np.meshgrid(g,g,indexing='ij');W=np.outer(w,w)
    e=1e-30; G=lambda x,y:(x-.4)*(y+.3)+.7*x*x-y*y+.2
    gg,ww=np.polynomial.legendre.leggauss(40)
    m=0
    for y0 in y0s:
        k=(lambda y:np.where(y.real>y0,(y-y0)**p,0)); dk=(lambda y:np.where(y.real>y0,p*(y-y0)**(p-1),0))
        x=U+0j;y=(1-V)*b*x+V*(1.2+tb*x)
        for _ in range(3):  # ε の 1 次だけなので数回で閉じる（ab=O(ε)）
            x=(1-U)*1j*e*k(y)+U; y=(1-V)*b*x+V*(1.2+tb*x)
        a=(1-U)*1j*e*dk(y); bb=(1-V)*b+V*tb
        J=(1-1j*e*k(y))*(1.2+tb*x-b*x)/(1-a*bb)
        q=(W*G(x,y)*J).sum().imag/e
        lo=max(0,min(1.2,y0)); s=(gg+1)/2*(1.2-lo)+lo
        ex=-(ww/2*(1.2-lo)*np.where(s>y0,(s-y0)**p,0)*G(0,s)).sum()
        m=max(m,abs(q-ex))
    return m
ns=[8,12,16,24,32,48,64]
print('道具(y0=-.1):',*['%.1e'%run(p,b,0,12,[-.1]) for p in(1,2,3) for b in(0,.5,1,-1)])
rng=np.random.default_rng(0);Y=rng.uniform(.05,1.15,400)
for p in(1,2,3):
    for b,tb in((0,0),(1e-3,0),(.5,0),(1,0),(-1,0),(1,1)):
        v=[run(p,b,tb,n,Y) for n in ns]
        print(p,b,tb,*['%.1e'%x for x in v],'傾き %.2f 後半 %.2f'%(np.polyfit(np.log(ns),np.log(v),1)[0],np.polyfit(np.log(ns[3:]),np.log(v[3:]),1)[0]))
