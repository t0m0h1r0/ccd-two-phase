import numpy as np, itertools
from scipy.interpolate import BSpline
from numpy.polynomial.legendre import leggauss
A=1/60
b=BSpline.basis_element(np.arange(-3,4.),extrapolate=False)
d=[b.derivative(k) if k else b for k in range(4)]
z=lambda f,x:np.nan_to_num(f(x))
ph=lambda x:z(d[0],x)+A*z(d[2],x); dph=lambda x:z(d[1],x)+A*z(d[3],x)
g,w=leggauss(8);g=(g+1)/2;w=w/2
def phase(N,lo,hi):
  """interval in node units (may exceed N); returns E: nodes(lo-9..hi+9) x inner"""
  J=np.arange(int(np.floor(lo))-9,int(np.ceil(hi))+10)
  c0,c1=int(np.ceil(lo-1e-13)),int(np.floor(hi+1e-13)) # full cells [c0,c1]
  inn=np.arange(c0-2,c1+3)  # support (j-3,j+3) contains a full cell
  E=np.zeros((len(J),len(inn)))
  for r,j in enumerate(J):
    if inn[0]<=j<=inn[-1]: E[r,j-inn[0]]=1;continue
    B=np.arange(6) if j<inn[0] else np.arange(len(inn)-6,len(inn))
    x=inn[B]
    for k in range(6): E[r,B[k]]=np.prod([(j-x[q])/(x[k]-x[q]) for q in range(6) if q!=k])
  return J,E
def pts(lo,hi):
  e=np.unique(np.r_[lo,np.arange(np.ceil(lo+1e-13),np.floor(hi-1e-13)+1),hi]);L=np.diff(e)
  return (e[:-1,None]+L[:,None]*g).ravel(),(L[:,None]*w).ravel()
class Sp:
  def __init__(s,N,a,c):
    s.N=N;h=1/N;s.iv=[(a,c),(c,a+N)]
    s.J,s.E=zip(*[phase(N,*i) for i in s.iv]);n0=s.E[0].shape[1];n1=s.E[1].shape[1]
    ev=lambda p,x:ph(x-s.J[p]) @ s.E[p]
    C=np.zeros((2,n0+n1))
    C[0,:n0]=ev(0,a);C[0,n0:]=-ev(1,a+N);C[1,:n0]=ev(0,c);C[1,n0:]=-ev(1,c)
    Q=np.linalg.svd(C)[2][2:].T;s.Z=[s.E[0] @ Q[:n0],s.E[1] @ Q[n0:]]
  def at(s,o,f=ph): # evaluate on quadrature points of config o, scaled weights
    out=[]
    for p in(0,1):
      x,W=pts(*o.iv[p]);out.append((f(x[:,None]-s.J[p]) @ s.Z[p],W/s.N))
    return out
def run(N,a,c,da,dc,rho=(1,1),mu=(1,1)):
  m=Sp(N,a+da,c+dc);n=Sp(N,a,c)
  st=lambda L,co:np.vstack([np.sqrt(co[p]*L[p][1])[:,None]*L[p][0] for p in(0,1)])
  Vm=st(m.at(m),rho);Dm=st(m.at(m,dph),mu)*N
  q,R=np.linalg.qr(Vm);D=np.linalg.solve(R.T,Dm.T).T  # ortho coordinates
  K=D.T @ D+np.eye(D.shape[1]);S=np.linalg.inv(K)
  Vmn=st(m.at(n),rho);Vn=st(n.at(n),rho);qn=np.linalg.qr(Vn)[0]
  F=np.linalg.solve(R.T,Vmn.T).T @ S;F=F-qn @ (qn.T @ F);F=F-qn @ (qn.T @ F)
  return np.linalg.norm(F,2),[e.shape[1] for e in m.E],[e.shape[1] for e in n.E]
if __name__=='__main__':
  print('道具 段=端',run(32,5.3,20.7,0,0)[0])
  J,E=phase(32,5.3,20.7);x=np.linspace(5.3,20.7,50);co=lambda k:None
  M=ph(x[:,None]-J) @ E;print('5次の再現',max(np.linalg.norm(M @ np.linalg.lstsq(M,((x-13)/8)**k,rcond=None)[0]-((x-13)/8)**k) for k in range(6)))
  for nm,rho,mu in(('比1',(1,1),(1,1)),('密度100粘性10',(1,100),(1,10))):
    for lab,mk in(('同じ表 .01',lambda h:(.01,.01,.1*h,.1*h)),('同じ .3/.7',lambda h:(.3,.7,h,h)),('同じ .99',lambda h:(.5,.99,-h,-h)),
      ('段が狭い(相1)',lambda h:(-h/2,.4,h,0)),('入れ替わり両端',lambda h:(-h/2,h/2,h,-h)),('並進 両端',lambda h:(-h/2,-h/2,h,h)),('逆向き',lambda h:(h/2,-h/2,-h,h))):
      o=[]
      for N in(16,32,64,128):
        h=1/N;ta,tc,da,dc=mk(h);r,mm,nn=run(N,N//4+ta,3*N//4+tc,da,dc,rho,mu);o.append(r)
      print(nm,lab,'自由 段',mm,'端',nn,['%.2e'%x for x in o],'÷h2',['%.3g'%(x*n*n) for x,n in zip(o,(16,32,64,128))],'傾き',['%.2f'%s for s in -np.diff(np.log2(o))])
