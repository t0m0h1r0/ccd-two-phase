import numpy as np
from scipy.optimize import linprog
rng=np.random.default_rng(1)
def incidence(n,edges):
    D=np.zeros((n,len(edges)))
    for j,(u,v) in enumerate(edges): D[u,j]=1; D[v,j]=-1
    return D
def C2(D,l,g):
    L=D @ np.diag(l) @ D.T
    phi=np.linalg.lstsq(L,g,rcond=None)[0]
    return np.abs(D.T @ phi).max(), D.T @ phi
def Cstar(D,l,g):
    m=len(l); # vars y(m), t ; min t s.t. D diag(l) y = g, |y|<=t
    c=np.zeros(m+1); c[-1]=1
    Aeq=np.hstack([D @ np.diag(l),np.zeros((D.shape[0],1))])
    A=np.vstack([np.hstack([np.eye(m),-np.ones((m,1))]),np.hstack([-np.eye(m),-np.ones((m,1))])])
    r=linprog(c,A_ub=A,b_ub=np.zeros(2*m),A_eq=Aeq,b_eq=g,bounds=[(None,None)]*m+[(0,None)])
    return r.x[-1]
def Pnorm(D,l):
    L=D @ np.diag(l) @ D.T
    P=D.T @ np.linalg.pinv(L) @ D @ np.diag(l)
    return np.abs(P).sum(1).max()
# known answer: path of m edges + direct edge c -> ratio (a+c)/(a/m+c), g from u to v
for m in (2,5,9):
    a=1.0;c=1e-6;n=m+1
    edges=[(i,i+1) for i in range(m)]+[(0,m)]
    l=np.array([a]*m+[c]);D=incidence(n,edges);g=np.zeros(n);g[0]=1;g[m]=-1
    print("cycle n=%d ratio %.4f formula %.4f n-1=%d Pnorm %.4f"%(n,C2(D,l,g)[0]/Cstar(D,l,g),(a+c)/(a/m+c),n-1,Pnorm(D,l)))
# random graphs: ratio <= Pnorm <= n-1; sup over y attains Pnorm
worst=0
for it in range(300):
    n=rng.integers(3,9); 
    edges=[(i,rng.integers(0,i)) for i in range(1,n)]
    for _ in range(rng.integers(1,6)):
        u,v=rng.choice(n,2,replace=False)
        if (u,v) not in edges and (v,u) not in edges: edges.append((u,v))
    l=10**rng.uniform(-3,0,len(edges)); D=incidence(n,edges)
    g=rng.normal(size=n); g-=g.mean()
    r=C2(D,l,g)[0]/Cstar(D,l,g); pn=Pnorm(D,l)
    assert r<=pn+1e-8 and pn<=n-1+1e-8,(r,pn,n)
    # attainment: y=sign(P row) 
    L=D @ np.diag(l) @ D.T; P=D.T @ np.linalg.pinv(L) @ D @ np.diag(l); f=np.abs(P).sum(1).argmax(); y=np.sign(P[f]); g2=D @ np.diag(l) @ y
    r2=C2(D,l,g2)[0]/Cstar(D,l,g2); assert r2>=pn-1e-7,(r2,pn)
    worst=max(worst,r/(n-1))
print("random ok; max ratio/(n-1)=%.3f"%worst)
