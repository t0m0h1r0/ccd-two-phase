import numpy as np
from t import Ph
import t
def rule(ph,K,n):
    g,w=np.polynomial.legendre.leggauss(n); t.g12,t.w12=(g+1)/2,w/2; return ph.pts(*K,0.)
rng=np.random.default_rng(1)
# worst slope: pick direction like the code (min over the piece) is approximated by the cell-centre rule in Ph.pts
for r in (1.42,2.0,2.84,5.,10.,20.):
    m={16:[0,0],24:[0,0]}
    for _ in range(200):
        ph=Ph(tuple(rng.random(2)),r,True); th=rng.random()*2*np.pi; K=(int(np.floor(ph.c[0]+r*np.cos(th))),int(np.floor(ph.c[1]+r*np.sin(th))))
        x,y,w=rule(ph,K,60)
        for n in (16,24):
            X,Y,W=rule(ph,K,n)
            for d,(z) in enumerate(((2,4),(5,10))):
                L=np.polynomial.legendre.legvander
                e=0
                for a in range(z[1]+1):
                    for b in range(z[1]+1):
                        if d==0 and a+b>4: continue
                        f=lambda X,Y:np.polynomial.legendre.legval(2*(X-K[0])-1,np.eye(z[1]+1)[a])*np.polynomial.legendre.legval(2*(Y-K[1])-1,np.eye(z[1]+1)[b])
                        e=max(e,abs(W@f(X,Y)-w@f(x,y)))
                m[n][d]=max(m[n][d],e)
    print(r,{n:['%.0e'%q for q in v] for n,v in m.items()},flush=True)
