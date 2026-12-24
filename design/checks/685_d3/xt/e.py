import sys; sys.path.insert(0,'../pk'); import numpy as np, itertools
from t import Ph,Sp
from numpy.polynomial import legendre as Lg
# (A) 両端は自由だが、台に満ちたセルが無い辺
def bad(ph,r):
    s=Sp(ph); R=int(r)+6; o=[]; n=0
    for a in range(-R,R+1):
        for b in range(-R,R+1):
            if not s.inner((a,b)): continue
            for t,q,ce in ((0,(a,b+1),[(i,j) for i in range(-3,3) for j in range(-2,3)]),(1,(a+1,b),[(i,j) for i in range(-2,3) for j in range(-3,3)])):
                if s.inner(q):
                    n+=1
                    if not any(s.full(a+i,b+j) for i,j in ce): o.append((t,a,b))
    return n,o
top=lambda r:np.ceil(r)
print('known example: outer circle, vertex in x, cap blocks 5 rows')
for r in (6.,20.):
    for chord in (2.5,3.5,4.5,5.5):  # 円の右端が格子の線 x=ceil(r) を弦 chord だけ越える
        sag=r-(r*r-chord**2/4)**.5
        for inn in (False,True):
            n,o=bad(Ph((top(r)+sag-r,.5),r,inn),r); print('r=%g chord %.1f %s edges %d bad %s'%(r,chord,'in ' if inn else 'out',n,o[:4]))
rng=np.random.default_rng(3)
for r in (6.,20.):
    for inn in (True,False):
        c=[len(bad(Ph(tuple(rng.random(2)),r,inn),r)[1])>0 for _ in range(60)]; print('random centre r=%g %s: placements with a bad edge %d/60'%(r,'in' if inn else 'out',sum(c)))
# (B) rho：両方向 5 次、直線の切り口（法線の角 a、一番近い角からの深さ d）
def rho(d,a,dx=5,dy=5):
    nx,ny=np.sin(a),np.cos(a); g,w=Lg.leggauss(12); br=[0,1]
    f=lambda x:(nx+ny-d-nx*x)/ny   # 残り：nx x+ny y < nx+ny-d
    if nx>1e-14: br+=[x for x in ((nx+ny-d)/nx,(nx-d)/nx) if 0<x<1]
    br=sorted(br); A=0
    V=lambda t,n:Lg.legvander(2*t-1,n)*np.sqrt(2*np.arange(n+1)+1)
    for p,q in zip(br[:-1],br[1:]):
        for t,wt in zip(p+(q-p)*(g+1)/2,w*(q-p)/2):
            h=min(1,max(0,f(t))); 
            if h<=0: continue
            Y=V((g+1)/2*h,dy); G=(Y.T*(w*h/2))@Y; X=V(np.array([t]),dx)[0]; A=A+wt*np.kron(np.outer(X,X),G)
    return np.linalg.eigvalsh(A)[0]
an=np.radians(np.linspace(0,45,46))
print('rho d=0',rho(0,.3))
for d in (.01,.02,.04,.08,.12,.16):
    v=[rho(d,a) for a in an]; print('d %.2f min %.4f at %d deg, 45deg %.4f | (5,4)/(4,5) min %.4f'%(d,min(v),np.argmin(v),v[-1],min(min(rho(d,a,5,4),rho(d,a,4,5)) for a in an)))
