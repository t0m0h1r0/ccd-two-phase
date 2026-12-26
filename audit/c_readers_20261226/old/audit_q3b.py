import numpy as np
from scipy import ndimage
def big_comps(a,b,R,cx,cy,n,minA):
    x=np.arange(0,a,n)+n/2; y=np.arange(0,b,n)+n/2
    X,Y=np.meshgrid(x,y,indexing='ij')
    out=(X-cx)**2+(Y-cy)**2>R*R
    lab,k=ndimage.label(out)
    if k==0: return 0
    sizes=ndimage.sum(out,lab,range(1,k+1))*n*n
    return int((sizes>minA).sum())
def disc(a,b,R,n=0.06,minA=0.05,m=61):
    for cx in np.linspace(-R,a+R,m):
        for cy in np.linspace(-R,b+R,m):
            if big_comps(a,b,R,cx,cy,n,minA)>=2: return (cx,cy)
    return None
for a,b in [(7,6),(8,7),(6,5),(20,7)]:
    lo,hi=0.5,3*max(a,b)
    for _ in range(14):
        mid=(lo+hi)/2
        if disc(a,b,mid,m=41): lo=mid
        else: hi=mid
    print(a,b,"sup R disconnected ~ %.2f"%lo, "diag/2=%.2f"%(np.hypot(a,b)/2), "pos",disc(a,b,lo*0.98,m=41))
