import numpy as np
from scipy import ndimage
def ncomp(a,b,R,cx,cy,n=0.05):
    x=np.arange(0,a,n)+n/2; y=np.arange(0,b,n)+n/2
    X,Y=np.meshgrid(x,y,indexing='ij')
    out=(X-cx)**2+(Y-cy)**2>R*R
    return ndimage.label(out)[1]
def Rc(a,b):
    return max((a*a/4+b*b)/(2*b),(b*b/4+a*a)/(2*a))
def scan(a,b,R):
    # centres on a grid around the rectangle
    best=0
    for cx in np.linspace(-R,a+R,41):
        for cy in np.linspace(-R,b+R,41):
            best=max(best,ncomp(a,b,R,cx,cy,0.08))
    return best
for a,b in [(7,6),(8,7),(6,5),(20,7)]:
    rc=Rc(a,b)
    print(a,b,"formula Rc=%.3f"%rc, "comps at 0.9Rc:",scan(a,b,0.9*rc),"at 1.1Rc:",scan(a,b,1.1*rc))
