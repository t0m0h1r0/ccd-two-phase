import numpy as np, sys
from scipy import ndimage
def comps_touching_S(Sa,Sb,layers,R,cx,cy,n,minA):
    a,b=Sa+2*layers,Sb+2*layers
    x=np.arange(0,a,n)+n/2; y=np.arange(0,b,n)+n/2
    X,Y=np.meshgrid(x,y,indexing='ij')
    out=(X-cx)**2+(Y-cy)**2>R*R
    lab,k=ndimage.label(out)
    inS=(X>layers)&(X<layers+Sa)&(Y>layers)&(Y<layers+Sb)
    cnt=0
    for i in range(1,k+1):
        m=(lab==i)&inS
        if m.sum()*n*n>minA: cnt+=1
    return cnt
def disc(Sa,Sb,layers,R,n=0.05,m=81,minA=0.01):
    a,b=Sa+2*layers,Sb+2*layers
    for cx in np.linspace(-R-1,a+R+1,m):
        for cy in np.linspace(-R-1,b+R+1,m):
            # only centres where circle meets rectangle (prune)
            if comps_touching_S(Sa,Sb,layers,R,cx,cy,n,minA)>=2: return (round(cx,2),round(cy,2))
    return None
Sa,Sb=6,5
for layers in (0,1):
    for R in (3,4,5,6,8,12):
        print("layers",layers,"R",R,disc(Sa,Sb,layers,R,m=61))
print("--- finer, layers=1")
for R in (0.5,1,1.5,2,2.5,3,4,5,7,12,20):
    print(R,disc(Sa,Sb,1,R,n=0.04,m=121,minA=0.005))
