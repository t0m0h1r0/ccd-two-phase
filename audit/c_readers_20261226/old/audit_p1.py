import numpy as np
rng=np.random.default_rng(3)
m,n=40,12
A=rng.normal(size=(m,n)); pt=rng.normal(size=n); b=A @ pt
Mk=rng.normal(size=(2,n))
# p_hat = LS solution of perturbed rhs (res nonzero)
bp=b+1e-6*rng.normal(size=m)
ph=np.linalg.lstsq(A,bp,rcond=None)[0]
res=b-A @ ph
d_true=Mk @ (ph-pt); d_form=-Mk @ np.linalg.pinv(A) @ res
print("1 formula: true %.3e vs -M A^+ res %.3e"%(np.linalg.norm(d_true),np.linalg.norm(d_form)))
print("  bound |M A^+||res| = %.3e  >= %.3e"%(np.linalg.norm(Mk @ np.linalg.pinv(A),2)*np.linalg.norm(res),np.linalg.norm(d_form)))
# column scaling: cond changes, M A^+ invariant (M scales with columns)
S=np.diag(10.0**rng.uniform(-6,0,n))
AS=A @ S; MS=Mk @ S   # p=S p~ : r_K = Mk p = (Mk S) p~
ph2=np.linalg.lstsq(AS,bp,rcond=None)[0]
print("2 cond A %.2e cond AS %.2e ; ||M A^+|| %.4e  ||MS (AS)^+|| %.4e ; err %.3e vs %.3e"%(np.linalg.cond(A),np.linalg.cond(AS),np.linalg.norm(Mk @ np.linalg.pinv(A),2),np.linalg.norm(MS @ np.linalg.pinv(AS),2),np.linalg.norm(Mk @ (ph-pt)),np.linalg.norm(MS @ (ph2-np.linalg.solve(S,pt)))))
# small cond but large sensitivity for one K: M aligned with weakest direction
U,s,Vt=np.linalg.svd(A,full_matrices=False)
M1=Vt[-1:]; M2=Vt[:1]
print("3 same cond %.2f: ||M_weak A^+|| %.3f  ||M_strong A^+|| %.3f"%(s[0]/s[-1],np.linalg.norm(M1 @ np.linalg.pinv(A),2),np.linalg.norm(M2 @ np.linalg.pinv(A),2)))
