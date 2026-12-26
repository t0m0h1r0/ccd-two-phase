import numpy as np
exec(open('audit_tie.py').read().split("rng=np.random")[0])
from scipy.signal import convolve2d
def best_loc(j,ok):
    jx,jy=j; best=None
    for lx in range(max(0,jx-12),min(ok.shape[0],jx+8)):
        for ly in range(max(0,jy-12),min(ok.shape[1],jy+8)):
            if not ok[lx,ly]: continue
            dx=max(lx-jx,0,jx-(lx+5)); dy=max(ly-jy,0,jy-(ly+5))
            key=(LAM[dx]*LAM[dy],dx+dy,lx,ly)
            if best is None or key<best[0]: best=(key,dx,dy)
    return best
def classify_hp(nx,th,s0):
    n=np.array([np.cos(th),np.sin(th)])
    a=np.arange(nx); X0,Y0=np.meshgrid(a,a,indexing='ij')
    cs=[X0*n[0]+Y0*n[1],(X0+1)*n[0]+Y0*n[1],X0*n[0]+(Y0+1)*n[1],(X0+1)*n[0]+(Y0+1)*n[1]]
    mn=np.minimum.reduce(cs); mx=np.maximum.reduce(cs)
    full=mn>=s0; meets=mx>s0
    nn=nx+1; inner=np.zeros((nn,nn),bool); outer=np.zeros((nn,nn),bool)
    for i in range(3,nx-2):
        for j in range(3,nx-2):
            f=full[i-3:i+3,j-3:j+3].any(); m=meets[i-3:i+3,j-3:j+3].any()
            inner[i,j]=f; outer[i,j]=(not f) and m
    return inner,outer
rng=np.random.default_rng(5); nx=60
mx_=0;ml=0;nob=0
for t in range(60):
    th=rng.uniform(0,2*np.pi); s0=30*0+rng.uniform(5,15)+ (0)
    # place boundary through the middle: n.x = s0 with x in [0,nx]; shift so it crosses
    n=np.array([np.cos(th),np.sin(th)]); s0=n @ np.array([nx/2,nx/2])+rng.uniform(-0.5,0.5)
    inner,outer=classify_hp(nx,th,s0); ok=convolve2d(inner.astype(int),np.ones((6,6),int),mode='valid')==36
    for j in zip(*np.nonzero(outer)):
        if not (12<j[0]<nx-12 and 12<j[1]<nx-12): continue
        b=best_loc(j,ok)
        if b is None: nob+=1
        else: mx_=max(mx_,b[1],b[2]); ml=max(ml,b[0][0])
print("half-plane, 60 random angles/offsets: max d =",mx_,"max Lam product",ml,"no block",nob)
rng=np.random.default_rng(9)
for R in (12,24,48,96):
    for phase in ('L','H'):
        mdx=0;nob=0;ml=0
        for t in range(10):
            nxx=int(2*R+40); cx,cy=nxx/2+rng.uniform(-.5,.5),nxx/2+rng.uniform(-.5,.5)
            inner,outer=classify(nxx,R,cx,cy,phase); ok=blocks_ok(inner)
            idx=list(zip(*np.nonzero(outer)))
            for j in idx[::max(1,len(idx)//150)]:
                b=best_loc(j,ok)
                if b is None: nob+=1
                else: mdx=max(mdx,b[1],b[2]); ml=max(ml,b[0][0])
        print("R=%d %s max d=%d maxLam=%d noBlock=%d"%(R,phase,mdx,ml,nob))
