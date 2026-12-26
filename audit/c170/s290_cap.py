import numpy as np, mpmath as mp
from s289_geom import phi,dphi,mp as _mp
mp.mp.dps=60
def curve(Nc,rounded=True,ctr=(24.0,24.0)):
    th=2*mp.pi/Nc;ph=sum(phi(mp.mpf(k))*mp.cos(k*th) for k in range(-3,4));rc=12/ph
    C=[]
    for j in range(Nc):
        cx=ctr[0]+rc*mp.cos(j*th);cy=ctr[1]+rc*mp.sin(j*th)
        if rounded: cx=mp.mpf(float(cx));cy=mp.mpf(float(cy))   # 倍精度の係数
        C.append((cx,cy))
    return C
def X(C,sg,d=0):
    Nc=len(C);x=y=mp.mpf(0)
    for j in range(Nc):
        for sh in (-1,0,1):
            s=sg-j-sh*Nc
            if -3<=s<3:
                w=phi(s) if d==0 else dphi(s);x+=C[j][0]*w;y+=C[j][1]*w
    return x,y
for Nc in (8,16):
  for rounded in (False,True):
    C=curve(Nc,rounded);xs=[X(C,mp.mpf(i)/2000)[0] for i in range(-300,301)]
    imax=max(range(len(xs)),key=lambda i:xs[i]);sg0=mp.mpf(imax-300)/2000
    # 極（x の最大）を磨く
    f=lambda s:X(C,s,1)[0];sgp=mp.findroot(f,sg0)
    xp,yp=X(C,sgp)
    print("Nc",Nc,"係数を倍精度に丸め" if rounded else "厳密な係数","：極 σ=%s  x−36=%s  y−24=%s"%(mp.nstr(sgp,5),mp.nstr(xp-36,5),mp.nstr(yp-24,5)))
