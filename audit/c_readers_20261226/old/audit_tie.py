import numpy as np, itertools
from math import comb
def lam(d):
    # Sum |Lagrange basis on nodes 0..5 at x=5+d|
    x=5+d; s=0
    for k in range(6):
        t=1.0
        for m in range(6):
            if m!=k: t*=(x-m)/(k-m)
        s+=abs(t)
    return s
LAM={d:lam(d) for d in range(0,30)}
assert abs(LAM[1]-63)<1e-9 and abs(LAM[2]-321)<1e-9 and abs(LAM[3]-1023)<1e-6
def classify(nx,R,cx,cy,phase):
    # cells a,b in [0,nx); cell [a,a+1]x[b,b+1]; node (i,j) at corner; support cells i-3..i+2 (6 cells)
    a=np.arange(nx)
    X0,Y0=np.meshgrid(a,a,indexing='ij')
    def dmin(x0,y0):
        dx=np.maximum(np.maximum(x0-cx,0),cx-(x0+1)); dy=np.maximum(np.maximum(y0-cy,0),cy-(y0+1))
        return np.hypot(dx,dy)
    def dmax(x0,y0):
        dx=np.maximum(abs(x0-cx),abs(x0+1-cx)); dy=np.maximum(abs(y0-cy),abs(y0+1-cy))
        return np.hypot(dx,dy)
    dmn,dmx=dmin(X0,Y0),dmax(X0,Y0)
    if phase=='L': full=dmx<=R; meets=dmn<R
    else: full=dmn>=R; meets=dmx>R
    nn=nx+1
    inner=np.zeros((nn,nn),bool); outer=np.zeros((nn,nn),bool)
    for i in range(3,nx-2):
        for j in range(3,nx-2):
            f=full[i-3:i+3,j-3:j+3].any(); m=meets[i-3:i+3,j-3:j+3].any()
            inner[i,j]=f; outer[i,j]=(not f) and m
    return inner,outer
def blocks_ok(inner):
    # ok[l_x,l_y]=all 6x6 nodes inner
    from scipy.signal import convolve2d
    c=convolve2d(inner.astype(int),np.ones((6,6),int),mode='valid')
    return c==36   # index [lx,ly]
def best(j,ok):
    jx,jy=j; best=None
    lxs,lys=np.nonzero(ok)
    for lx,ly in zip(lxs,lys):
        dx=max(lx-jx,0,jx-(lx+5)); dy=max(ly-jy,0,jy-(ly+5))
        if dx>8 or dy>8: continue
        key=(LAM[dx]*LAM[dy],dx+dy,lx,ly)
        if best is None or key<best[0]: best=(key,dx,dy)
    return best
rng=np.random.default_rng(0)
nx=96
print("R/h  phase  max_dx max_dy  maxLam  nNoBlock  nOuter")
for R in (4,5,6,8,10,12,16,24):
    for phase in ('L','H'):
        mdx=mdy=0; ml=0; nob=0; no=0
        for t in range(6):
            cx,cy=nx/2+rng.uniform(-.5,.5),nx/2+rng.uniform(-.5,.5)
            inner,outer=classify(nx,R,cx,cy,phase); ok=blocks_ok(inner)
            for j in zip(*np.nonzero(outer)):
                no+=1
                b=best(j,ok)
                if b is None: nob+=1
                else:
                    mdx=max(mdx,b[1]); mdy=max(mdy,b[2]); ml=max(ml,b[0][0])
        print("%4d %s  %d %d  %8.0f  %d  %d"%(R,phase,mdx,mdy,ml,nob,no))
