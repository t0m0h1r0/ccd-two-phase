import numpy as np
r=np.random.default_rng(0)
n,k=6,9
Sp,Sm=r.normal(size=(k,n)),r.normal(size=(k,n)); Mp,Mm=Sp.T @ Sp,Sm.T @ Sm
# rectangular factors: choose a_+, a_-, w satisfying the relation (solve for w by least squares, then project a_+)
w=r.normal(size=n); am=r.normal(size=n)
ap=np.linalg.lstsq(Sp,(Sp+Sm) @ w-Sm @ am,rcond=None)[0]
print("T2 relation residual",np.linalg.norm((Sp+Sm) @ w-Sp @ ap-Sm @ am),"(nonzero when not solvable)")
# square factors (generic, non-symmetric)
Sp,Sm=r.normal(size=(n,n)),r.normal(size=(n,n)); ap,am=r.normal(size=n),r.normal(size=n)
w=np.linalg.solve(Sp+Sm,Sp @ ap+Sm @ am); Mp,Mm=Sp.T @ Sp,Sm.T @ Sm
dE=.5*(ap @ Mp @ ap-am @ Mm @ am); rhs=w @ (Mp @ ap-Mm @ am)-.5*w @ (Mp-Mm) @ w
print("T2 identity (nonsymmetric factors)",abs(dE-rhs))
# T7: necessity/sufficiency with C (2 columns)
C=r.normal(size=(n,2)); D=r.normal(size=(n,n)); D=D+D.T
P=C @ np.linalg.pinv(C); D=D-P @ D@P   # enforce C^T D C = 0
V=-D @ C/2; G=np.linalg.inv(C.T @ C)
K=V @ G@C.T-C @ G@V.T+C @ G@(C.T @ V) @ G@C.T
A=-D/2+K
print("T7 skew",np.linalg.norm(K+K.T),"AC+DC",np.linalg.norm(A @ C+D @ C),"sym",np.linalg.norm(A+A.T+D))
