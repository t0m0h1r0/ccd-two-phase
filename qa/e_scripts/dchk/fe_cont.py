import numpy as np, scipy.linalg as sl
def mu_cont(Ny,s1,s2,r,nel=2400):
    h=Ny/nel; x=np.arange(nel)*h; # nodes; make interfaces coincide with nodes by choosing nel multiple: s positions snapped
    rho=np.where(((x+h/2-s1)%Ny)<((s2-s1)%Ny),r,1.0)   # cell-wise
    K=np.zeros((nel,nel)); M=np.zeros((nel,nel))
    for e in range(nel):
        a,b=e,(e+1)%nel; k=rho[e]/h*np.array([[1,-1],[-1,1]]); m=rho[e]*h/6*np.array([[2,1],[1,2]])
        for i,ii in enumerate((a,b)):
            for j,jj in enumerate((a,b)): K[ii,jj]+=k[i,j]; M[ii,jj]+=m[i,j]
    w=sl.eigh(K,M,eigvals_only=True,subset_by_index=[0,4]); return w
for Ny,wd in ((16,8),(15,7)):
    for r in (1,1e3,1e6,1e9,1e12):
        # interface positions snapped to the FE grid: nel multiple of Ny*? ensure s1=4 (theta=0) exact; continuous mu independent of theta
        nel=Ny*150
        w=mu_cont(Ny,4.0,4.0+wd,r,nel); print("Ny=%d r=%g  mu_cont[0..3]=%s"%(Ny,r,["%.10f"%x for x in w[:4]]),flush=True)
