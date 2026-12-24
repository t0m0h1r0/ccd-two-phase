import numpy as np, scipy.linalg as sl
A=np.array([[1,.5],[0,3**.5/2]]); Bd=2*np.pi*np.linalg.inv(A).T; area=np.linalg.det(A)
R=.9; n=241; g=(np.arange(n)+.5)/n*2*R-R; X,Y=np.meshgrid(g,g,indexing='ij'); b=lambda x,y:np.clip(1-(x*x+y*y)/R**2,0,None)**4
S=sum(b(X-A[0,0]*i-A[0,1]*j,Y-A[1,1]*j) for i in range(-3,4) for j in range(-3,4))
w=(b(X,Y)/S).ravel()*(2*R/n)**2/area; m=w>0; P=np.c_[X.ravel(),Y.ravel()][m]; w=w[m]
I=np.array([(i,j) for i in range(-7,8) for j in range(-7,8)]); L=I @ Bd.T
L=L[np.hypot(*L.T)<45]
def ph(xi,k):
    f=np.exp(-1j*xi @ P.T) @ w
    if k==2: f=f*np.prod(np.sinc(xi @ A/2/np.pi),axis=1)
    return f
def mats(th,k):
    xi=L+th; f=np.abs(ph(xi,k))**2; r2=(xi**2).sum(1)
    G=np.einsum('i,ij,ik->jk',f,xi,xi); H=np.einsum('i,ij,ik->jk',f*r2,xi,xi)
    return f.sum(),(f*r2).sum(),G,H
def kap2(th,k): M,N,G,H=mats(th,k); return np.linalg.eigvalsh(G)[0]/N
def Ab(th,k):
    M,N,G,H=mats(th,k); return np.sqrt(sl.eigh(M*np.eye(2),G @ np.linalg.solve(H,G),eigvals_only=True)[-1])
for k in(1,2): print('win',k,'max|phihat(dual)| %.1e'%np.abs(ph(L[np.hypot(*L.T)>1e-9],k)).max(),'phihat(0) %.6f'%ph(np.zeros((1,2)),k)[0].real)
q=(np.arange(24)+.5)/24; print('win1 min kappa^2 over net %.4f'%min(kap2(Bd @ np.array([s,t]),1) for s in q for t in q))
T=[.4,.2,.1,.05]; d=np.array([np.cos(.3),np.sin(.3)])
for nm,f,k in(('K win1',kap2,1),('K win2',kap2,2),('A win1',Ab,1),('A win2',Ab,2)):
    v=np.array([f(t*d,k) for t in T]); print(nm,' '.join('%.4g'%x for x in v),'slopes',np.round(np.diff(np.log(v))/np.log(.5),2))
