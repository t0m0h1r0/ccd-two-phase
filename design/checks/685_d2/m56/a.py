import numpy as np, mpmath as mp
mp.mp.dps=50
eps=2.0**-53*2;rng=np.random.default_rng(1)
def area(P,dtype):
    # P: 辺ごとの (x の係数4, y の係数4)。1/2∮(x y' - y x') dt を閉じた式で
    s=0
    for cx,cy in P:
        e=0
        for i in range(4):
            for j in range(4):
                if i==j or i+j==0:continue
                e=e+(cx[i]*cy[j]*(j-i))/dtype(i+j)
        s=s+e
    return s/dtype(2)
def bez(p,q,d1,d2):  # 端点 p,q をちょうど通る 3 次：p + (q-p)t + t(1-t)(d1 + d2 t)
    return [p,q-p+d1,d2-d1,-d2]
def make(w,shift,h):
    # セルの単位で作り、倍精度の座標へ丸めてから係数を作る（使う入力はこの丸めた点）
    y0,y1=0.02,0.97;a=rng.uniform(-.02,.02,8);x0=rng.uniform(.1,.8)
    p=[(x0,y0),(x0+w,y0+a[0]*w),(x0+w+a[1],y1+a[2]*w),(x0+a[1],y1)]
    c=[[a[3]*w,a[4]*w],[a[5],a[6]],[a[3]*w,a[7]*w],[-a[5],-a[6]]]
    return p,c
for w in (1e-15,1e-12,1e-8,1e-4,1e-1):
    R=[]
    for name,N in (('セル',None),('全体',128)):
        m=0;m2=0
        for t in range(400):
            p,c=make(w,0,1);h=1.0 if N is None else 1.0/N;s=np.zeros(2) if N is None else rng.integers(20,100,2)*h
            Pe=[];Pd=[]
            q=[(mp.mpf(float(x)),mp.mpf(float(y))) for x,y in p]
            Q=[(float(s[0]+h*x),float(s[1]+h*y)) for x,y in p]
            for k in range(4):
                n=(k+1)%4
                Pe.append((bez(q[k][0],q[n][0],mp.mpf(c[k][0]),mp.mpf(c[k][1])),bez(q[k][1],q[n][1],mp.mpf(0),mp.mpf(0))))
                Pd.append((bez(Q[k][0],Q[n][0],h*c[k][0],h*c[k][1]),bez(Q[k][1],Q[n][1],0.,0.)))
            A=area(Pe,mp.mpf);D=area(Pd,float)/h**2 if N else area(Pd,float)
            m=max(m,abs(float(mp.mpf(float(D))-A))/eps)
        R.append('%s p=%.1f'%(name,m))
    print('幅 %.0e'%w,' '.join(R))
from numpy.polynomial.legendre import leggauss
g=(leggauss(24)[0]+1)/2
for w in (1e-15,1e-14,1e-13,1e-12,1e-10):
    neg=0;tot=0
    for t in range(2000):
        x0,a,b,c=rng.uniform(.1,.8),*rng.uniform(-.05,.05,3);y=g
        L=x0+a*y+b*y*y+c*y**3;Rr=(x0+w)+(a-w)*y+b*y*y+c*y**3   # 上で幅 0 に細る
        d=Rr-L;neg+=(d<=0).sum();tot+=len(g)
    print('細る片 幅 %.0e R-L<=0 の点の割合 %.4f'%(w,neg/tot))
print('24 点の一番端の点 %.2e'%g.min())
