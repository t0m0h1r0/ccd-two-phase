import numpy as np, g1
from numpy.polynomial.legendre import leggauss
for q in (12,30):
    g,w=leggauss(q); g=(g+1)/2; w=w/2
    for t in (0.,.098,.7,2.,np.pi): print(q,'th %.3f'%t,np.array2string(np.linalg.svd(g1.F(g,t)*np.sqrt(w),compute_uv=False),precision=2))
