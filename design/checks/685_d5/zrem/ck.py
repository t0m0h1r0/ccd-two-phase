import numpy as np
from numpy.polynomial import legendre as Lg
def ck(L,m,n):  # square side L (h=1), vector polys tensor degree<=n ; Pi = total degree <=m
    x,w=Lg.leggauss(n+3); s=np.sqrt((2*np.arange(n+1)+1)/L); P=np.array([Lg.legval(x,np.eye(n+1)[i]) for i in range(n+1)]).T*s
    dP=np.array([Lg.legval(x,Lg.legder(np.eye(n+1)[i])) if i else 0*x for i in range(n+1)]).T*s*2/L; W=w*L/2
    M=np.eye(n+1); K=dP.T@(W[:,None]*dP); C=P.T@(W[:,None]*dP) # C_ij=int P_i P_j'
    Kx=np.kron(K,M);Ky=np.kron(M,K); X=np.kron(C.T,C)  # int (dx phi_a)(dy phi_b): (C.T)_{ii'}, C_{jj'}
    # |D|^2 = ux_x^2+uy_y^2+.5(ux_y+uy_x)^2
    A=np.block([[Kx+.5*Ky,.5*X.T],[.5*X,Ky+.5*Kx]])
    d=np.add.outer(np.arange(n+1),np.arange(n+1)).ravel(); hi=np.tile(d>m,2); lo=~hi
    # sup |v_hi|^2/ min_lo A : Schur complement (min over lo part, rigid motions in the kernel)
    S=A[np.ix_(hi,hi)]-A[np.ix_(hi,lo)]@np.linalg.pinv(A[np.ix_(lo,lo)],rcond=1e-11)@A[np.ix_(lo,hi)]
    return 1/np.sqrt(np.linalg.eigvalsh((S+S.T)/2)[0])
for L in(3,5):
    for m in(2,3): print(L,m,[round(ck(L,m,n),4) for n in(6,8,10,12)])
