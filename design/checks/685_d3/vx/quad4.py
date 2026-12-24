# D2 8030559112 sec.3 piece: {0<x<X(y), 0<y<Y(x)}, X=1-d cos(2pi(y-.4)/N), Y=1-d cos(2pi(x-.4)/N), d=1.8/N.  three rules; error in the orthonormal (5,5) basis, reference = split rule 40 pts
import numpy as np
from numpy.polynomial import legendre as Lg
gl=lambda n:(lambda g,w:((g+1)/2,w/2))(*Lg.leggauss(n))
def leg(t,n=6): return np.stack([Lg.legval(2*t-1,np.eye(n)[j])*np.sqrt(2*j+1) for j in range(n)],1)
def G(x,y,w): u=(leg(x)[:,:,None]*leg(y)[:,None,:]).reshape(len(x),-1); return (u.T*w)@u
def rules(N,z=.4):
    d=1.8/N;k=2*np.pi/N; X=lambda y:1-d*np.cos(k*(y-z)); dX=lambda y:d*k*np.sin(k*(y-z)); Y,dY=X,dX
    xc=1.
    for _ in range(200): xc=X(Y(xc))
    yc=Y(xc)
    def four(n):
        g,w=gl(n);S,T=[a.ravel() for a in np.meshgrid(g,g,indexing='ij')];W=np.outer(w,w).ravel();x,y=S.copy(),T.copy()
        for _ in range(40): x=S*X(y);y=T*Y(x)
        return x,y,W*X(y)*Y(x)/(1-S*dX(y)*T*dY(x))
    def split(n):   # corner (0,0)->(xc,yc): below: inner x from ray to X(y); above: inner y from ray to Y(x)
        g,w=gl(n);S,T=[a.ravel() for a in np.meshgrid(g,g,indexing='ij')];W=np.outer(w,w).ravel()
        y=yc*S;l=xc*S;x=l+T*(X(y)-l);w1=W*yc*(X(y)-l); x2=xc*S;l2=yc*S;y2=l2+T*(Y(x2)-l2);w2=W*xc*(Y(x2)-l2)
        return np.r_[x,x2],np.r_[y,y2],np.r_[w1,w2]
    def one(n):     # outer x, cut at the extreme of X and at the corner / end values; inner y in {y<Y(x), X(y)>x}
        g,w=gl(n);out=[];ends=sorted({0.,X(z),X(0.),xc}); 
        for a,b in zip(ends[:-1],ends[1:]):
            for gi,wi in zip(g,w):
                x=a+(b-a)*gi; top=Y(x); c=(1-x)/d; r=np.arccos(np.clip(c,-1,1))/k   # X(y)>x  <=> cos<c <=> |y-z|>r
                seg=[(0.,top)] if c>=1 else [(0.,min(top,z-r)),(max(0.,z+r),top)]
                for p,q in seg:
                    if q>p: out.append(np.stack([x+0*g,p+(q-p)*g,(b-a)*wi*(q-p)*w]))
        return tuple(np.concatenate(out,1))
    return dict(one=one,split=split,four=four)
for N in (24,48,96):
    r=rules(N); ref=G(*r['split'](40)); print(N,'ref check %.1e'%np.abs(np.linalg.eigvalsh(ref-G(*r['four'](40)))).max(),{(k,n):'%.1e'%np.abs(np.linalg.eigvalsh(G(*r[k](n))-ref)).max() for k in r for n in (8,12,24)})
