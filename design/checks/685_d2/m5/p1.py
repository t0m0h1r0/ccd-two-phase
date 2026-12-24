import numpy as np
g,w=np.polynomial.legendre.leggauss(40)
def tri(P,F,f):   # ∫ f(x,y)*(P1 with nodal F)
    P=np.array(P,float);J=abs(np.linalg.det(np.array([P[1]-P[0],P[2]-P[0]])));u=(g+1)/2;s=0
    for a,wa in zip(u,w/2):
        b=u*(1-a);wb=w/2*(1-a);X=P[0]+a*(P[1]-P[0])+b[:,None]*(P[2]-P[0]);s+=wa*np.sum(wb*f(X)*(F[0]*(1-a-b)+F[1]*a+F[2]*b))
    return s*J
def fan(V,F,f):
    V=np.array(V,float);c=V.mean(0);fc=np.mean(F);n=len(V);return sum(tri([V[i],V[(i+1)%n],c],[F[i],F[(i+1)%n],fc],f) for i in range(n))
rng=np.random.default_rng(1);A=rng.normal(size=(2,3))
for d,lab in ((2,"b''"),(4,"b''''")):
    for ax in (0,1):
        f=lambda X:sum((2*np.pi*(k+1))**(d-4)*(A[0,k]*np.cos(2*np.pi*(k+1)*X[:,ax])+A[1,k]*np.sin(2*np.pi*(k+1)*X[:,ax])) for k in range(3))
        s=0
        for i in (-1,0):
            for j in (-1,0):
                V=[(i,j),(i+1,j),(i+1,j+1),(i,j+1)];s+=fan(V,[float(v==(0,0)) for v in V],f)
        V=[(0,0),(1,0),(1,.4),(.3,1),(0,1)];print(lab,'xy'[ax],'頂点の関数 %.1e'%s,'対照（五角 1 枚） %.1e'%fan(V,[0,0,1,0,0],f))
