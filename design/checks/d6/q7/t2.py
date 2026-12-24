from l import *
for nq in (8,12,16,24):
    M=Mod(32,10,.3,nq);h=M.h;x,w=np.polynomial.legendre.leggauss(nq);x=h*(x+1)/2;w=h*w/2
    for m0 in(1,10):
        ks,kap,F,c=M.solve(m0,4);V=M.field(ks,kap,c,x,M.y,M.D,M.D1);W=np.outer(w,M.w*M.rho).ravel();W=np.r_[W,W]
        d=(abs(V)**2*W[:,None]).sum(0);e=np.array([h*(9)**2/M.ab(k)[0] for k in ks])-(F*c).sum(0)
        print(nq,m0,'kh',(ks*h).round(1)[[4,3,5,0]],'相対の差',(d/e-1)[[4,3,5,0]])
