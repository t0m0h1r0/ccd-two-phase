import numpy as np
from math import comb
L=12; nodes=np.arange(-2,L+3); fr=np.arange(1,L+3)
def phi(x,d=0):
    s=np.zeros_like(x)
    for i in range(7):
        t=np.maximum(x-(i-3),0); c=(-1)**i*comb(6,i)
        s=s+c*((t**3/360+t**5/120) if d==0 else (t**2/120+t**4/24))
    return s
def phiL(x,d=0):  # 偶・奇を使い、左の端から数えて桁落ちを避ける
    x=np.asarray(x,float); return np.where(x<=0,phi(np.minimum(x,0),d),(1 if d==0 else -1)*phi(-np.maximum(x,0),d))
g,w=np.polynomial.legendre.leggauss(8)
def gram(a,b,d=0):
    x=a+(b-a)*(g+1)/2; B=np.array([phiL(x-j,d) for j in nodes]); return (B*(w*(b-a)/2)) @ B.T
T=np.zeros((len(nodes),len(fr)))
for a,j in enumerate(nodes):
    if j>=1: T[a,j-1]=1
    else:
        for k in range(1,7): T[a,k-1]=np.prod([(j-m)/(k-m) for m in range(1,7) if m!=k])
x=np.linspace(.1,.9,5); print('sum-1',max(abs(sum(phiL(x+k) for k in range(-4,5))-1)))
U=sum(gram(k,k+1) for k in range(1,L)); U1=sum(gram(k,k+1,1) for k in range(1,L))
def top(N,D):
    l,V=np.linalg.eigh(D); W=V/np.sqrt(l); return np.linalg.eigvalsh(W.T @ N @ W)[-1]
R=[]
for e in [1]+[10.**-k for k in range(1,13)]:
    # 切れた部分は Γ からの距離で書かず、点の差を直に取る
    C=gram(1-e,1) if e>1e-15 else 0; C1=gram(1-e,1,1)
    t=e*(g+1)/2  # φ_{-2}: 台の右端 1 からの距離
    f=t**3/360+t**5/120; f1=t**2/120+t**4/24
    ctl=(w @ f1**2)/(w @ f**2)*e*e
    M=T.T @ (U+C) @ T; Mu=T.T @ U @ T; K=T.T @ (U1+C1) @ T
    b=T.T @ np.array([phiL(np.array([1-e-j]))[0] for j in nodes]); b=b[:,None]
    r=(top(M,Mu),top(b @ b.T,M),top(K,M),top(T.T @ C @ T,M)); R.append((e,)+r)
    print('%.0e A %.4g B %.4g C %.4g D %.4g  対照*eta^2 %.4f'%(e,*r,ctl), 'cond Mu %.2g'%np.linalg.cond(Mu) if e==1 else '')
R=np.array(R); s=R[R[:,0]<=1.1e-2]
for n,k in zip('ABC',(1,2,3)): print(n,'small eta max/min',s[:,k].max()/s[:,k].min(),'all',R[:,k].max()/R[:,k].min())
print('D slope',np.diff(np.log10(s[:,4]))/np.diff(np.log10(s[:,0])))
