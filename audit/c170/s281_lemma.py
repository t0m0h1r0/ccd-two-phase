import numpy as np, scipy.linalg as sl
rng=np.random.default_rng(1)
def spd(n):
    A=rng.normal(size=(n,n));return A @ A.T+0.1*np.eye(n)
n,m=14,5
M=spd(n);K=spd(n) @ np.diag(np.logspace(0,3,n))[:n,:n]*0+spd(n)*50
B=rng.normal(size=(m,n))
Z=sl.null_space(B)
def proj(W):  # W-orthogonal projection onto ker B
    return Z @ np.linalg.solve(Z.T @ W @ Z,Z.T @ W)
def nrm2(P,W):
    L=np.linalg.cholesky(W);return np.linalg.norm(L.T @ P @ np.linalg.inv(L.T),2)**2
S0=B @ np.linalg.solve(M,B.T);S1=B @ np.linalg.solve(K,B.T)
worst=9;ok=True
for g in [1e-4,1e-2,1,1e2,1e4]:
    S=B @ np.linalg.solve(M+g*K,B.T)
    H=np.linalg.inv(np.linalg.inv(S0)+g*np.linalg.inv(S1))
    rho=sl.eigh(S,H,eigvals_only=True)[0]
    for W in (M,K,M+0.3*K):
        P=proj(W);lb=1/max(nrm2(P,M),nrm2(P,K))
        ok&=rho>=lb-1e-12;worst=min(worst,rho-lb)
    print(g,rho,lb)
print("lemma ok",ok,worst)
# §1 additivity: two blocks sharing lambda
n1=n2=8;p=3;ml=4
M1,M2,K1,K2=spd(n1),spd(n2),spd(n1),spd(n2)
D1=rng.normal(size=(p,n1));D2=rng.normal(size=(p,n2));T1=rng.normal(size=(ml,n1));T2=rng.normal(size=(ml,n2))
B1=np.vstack([D1,T1]);B2=np.vstack([np.hstack([D2,np.zeros((p,0))]),-T2])
# full: unknown a=(q1,q2,lam): rows q1(p),q2(p),lam(ml)
Bf=np.zeros((2*p+ml,n1+n2));Bf[:p,:n1]=D1;Bf[2*p:,:n1]=T1;Bf[p:2*p,n1:]=D2;Bf[2*p:,n1:]=-T2
Mf=sl.block_diag(M1,M2)
Sf=Bf @ np.linalg.solve(Mf,Bf.T)
S1_=np.zeros_like(Sf);
b1=np.vstack([D1,T1]);S1a=b1 @ np.linalg.solve(M1,b1.T)
b2=np.vstack([D2,-T2]);S2a=b2 @ np.linalg.solve(M2,b2.T)
Sg=np.zeros_like(Sf)
i1=list(range(p))+list(range(2*p,2*p+ml));i2=list(range(p,2*p))+list(range(2*p,2*p+ml))
Sg[np.ix_(i1,i1)]+=S1a;Sg[np.ix_(i2,i2)]+=S2a
print("additive err",np.abs(Sf-Sg).max())
