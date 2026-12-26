import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla, scipy.linalg as sl
kap=1.0;L=14.0
for h in (0.1,0.05):
    n=int(L/h)            # nodes x_j=-L+j h, j=0..n ; a(x_0)=b(x_0)=0 ; x_n=0
    N=n                   # unknown nodes 1..n
    D=(sp.diags([-np.ones(N),np.ones(N-1)],[0,-1],shape=(N,N))/h).tocsr() # a'_{j-1/2}=(a_j-a_{j-1})/h, rows 1..n -> cells
    # cells c=1..n midpoint; a'(c)=D a ; avg of b = (b_j+b_{j-1})/2
    Av=(sp.diags([np.ones(N),np.ones(N-1)],[0,-1],shape=(N,N))/2).tocsr()
    I=sp.identity(N)
    Cq=h*sp.hstack([D,kap*Av])           # (Q_c, a'+kb)_cells, weight h ; (1/2 factors cancel: both sides carry 1/2 -> use same scaling)
    # K on a,b: ∫(a'^2+k^2 a^2): energy form with midpoint a avg
    Kab=h*(D.T @ D+kap**2*(Av.T @ Av))
    K=sp.block_diag([Kab,Kab]).tocsc()
    lam=np.zeros(2*N);lam[N-1]=1.0   # a(0)=a_n
    C=sp.vstack([Cq,sp.csr_matrix(lam)]).tocsc()
    Kinv_Ct=sla.splu(K).solve(C.T.toarray())
    S=C @ Kinv_Ct
    Nm=np.diag(np.r_[h*np.ones(N),1/kap])  # ‖Q‖²+λ²/κ
    w=sl.eigh(S,Nm,eigvals_only=True)
    print(h,w[:3],w[-3:])
