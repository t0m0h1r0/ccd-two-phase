import numpy as np, scipy.linalg as sl
from numpy.polynomial.legendre import leggauss
tp=2*np.pi
a=lambda x:1+.5*np.sin(tp*x); da=lambda x:.5*tp*np.cos(tp*x)
b=lambda x:1.2+.5*np.cos(tp*x+.3); db=lambda x:-.5*tp*np.sin(tp*x+.3)
f=lambda x:1+.4*np.cos(tp*x+1)
# C1 quartic basis on [0,1]: value0,slope0,value1,slope1,bubble
P=[np.poly1d([2,-3,0,1]),np.poly1d([1,-2,1,0]),np.poly1d([-2,3,0,0]),np.poly1d([1,-1,0,0]),16*np.poly1d([1,-2,1,0,0])]
def mat(x,N,d=0):
  x=np.mod(x,1); c=np.minimum((x*N).astype(int),N-1); s=x*N-c
  M=np.zeros((len(x),3*N)); r=np.arange(len(x))
  for i,(p,o,k) in enumerate(zip(P,(0,0,1,1,0),(0,1,0,1,2))):
    M[r,3*((c+o)%N)+k]+=(p.deriv(d) if d else p)(s)*N**d
  return M
def inv(y,t,u,du):
  x=y-t*u(y)
  for _ in range(50): x=x-(x+t*u(x)-y)/(1+t*du(x))
  return x
def pieces(br,n):
  x,w=leggauss(n); br=np.sort(br); h=np.diff(br)
  return (br[:-1,None]+h[:,None]*(x+1)/2).ravel(),(h[:,None]*w/2).ravel()
def brk(N,t,u,du):
  g=np.arange(N+1)/N; i=np.mod(inv(np.arange(N)/N,t,u,du),1); return np.r_[g,i]
old={}
for N in (16,32,64,128):
  h=1/N;t=h*h; g0=np.arange(N+1)/N
  x,w=pieces(g0,20); V=mat(x,N); D=mat(x,N,1); M=V.T@(w[:,None]*V); H=M+D.T@(w[:,None]*D); L=sl.cholesky(H,lower=True)
  dual=lambda r:np.linalg.norm(sl.solve_triangular(L,r,lower=True))
  xA,wA=pieces(g0,8); e,we=pieces(brk(N,t,a,da),8); xB=np.mod(e+t*a(e),1); wB=we*(1+t*da(e))
  # reference for stage
  xr,wr=pieces(brk(N,t/2,b,db),20); half=lambda z:z+t/2*b(z)
  Vr=mat(half(xr),N); ref=Vr.T@(wr*t*f(xr)); Mr=Vr.T@(wr[:,None]*Vr); out=[]
  for X,W in((xA,wA),(xB,wB)):
    Vh=mat(half(X),N); out.append(dual(Vh.T@(W*t*f(X))-ref))
    G=Vh.T@(W[:,None]*Vh); out.append(np.abs(sl.eigh(G,Mr,eigvals_only=True)-1).max())
  VB=mat(xB,N); out.append(np.abs(sl.eigh(VB.T@(wB[:,None]*VB),M,eigvals_only=True)-1).max())
  # transfer: old points A carry f(x) v(Phi x) with jac; new points B (in old coords e)
  F=lambda X,W:mat(X+t*a(X),N).T@(W*(1+t*da(X))*f(X))
  out.append(dual(F(e,we)-F(xA,wA)))
  out.append(dual(mat(xB,N).T@(wB*t*f(xB))-V.T@(w*t*f(x))))
  cs=np.bincount((xB*N).astype(int),wB,N); out.append(np.abs(cs*N-1).max()); 
  o=np.array(out); print(N,' '.join('%.2e'%v for v in o),'minw>0',(wB>0).all()); 
  if old is not None and len(old): print('   slope',np.round(np.log2(old['o']/o),2))
  old={'o':o}
print('cols: 段A 行列A 段B 行列B 終わりB 移し替え 対照 セル和')
