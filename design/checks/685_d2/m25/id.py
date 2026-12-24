import numpy as np
r=np.random.default_rng(3);n=14;w=np.diag(r.uniform(1,50,n));ip=lambda a,b:a @ w @ b
def proj(Z): return Z @ np.linalg.solve(Z.T @ w @ Z,Z.T @ w)
m=0
for _ in range(50):
    Zm,Z1=r.normal(size=(n,8)),r.normal(size=(n,7));P=proj(Z1);Q=proj(Zm)
    K=r.normal(size=(n,n));K=K @ K.T
    u,q,rp=r.normal(size=(3,n))
    c=np.linalg.solve(Zm.T @ (2*w+K) @ Zm,Zm.T @ w @ (2*(u+q)));e=Zm @ c  # 2(e-u-q)+a(e,.)=0
    x=2*e-u; u1=P @ (x+rp-2*q); R=np.eye(n)-P; X=x+rp
    lhs=ip(u1,u1)
    rhs=ip(u,u)-2*e @ K @ e+2*ip(x,rp)+ip(rp,rp)-2*ip(q,u1-u)-2*ip(q,rp)+2*ip(R @ q,X)-ip(R @ X,R @ X)
    m=max(m,abs(lhs-rhs)/lhs)
print('恒等式の相対の差',m)
