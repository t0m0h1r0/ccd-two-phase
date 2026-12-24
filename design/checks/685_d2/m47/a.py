import numpy as np
from scipy.interpolate import BSpline
def B(Nc,s):
  H=2*np.pi/Nc; b=BSpline.basis_element(np.arange(7)-3.,extrapolate=False); d=b.derivative()
  x=(s[:,None]/H-np.arange(Nc)[None,:]+Nc/2)%Nc-Nc/2
  return np.nan_to_num(b(x)),np.nan_to_num(d(x))/H
g,w=np.polynomial.legendre.leggauss(8)
def go(N,p,kf):
  Nc=2*N//3;h=2*np.pi/N;H=2*np.pi/Nc;k=kf(h)
  s=((np.arange(Nc)[:,None]+(g+1)/2)*H).ravel();ws=np.tile(w*H/2,Nc)
  nm=lambda f:np.sqrt((ws*f*f).sum())
  a=h**p*np.sin(k*s);da=h**p*k*np.cos(k*s)
  P,D=B(Nc,s); sj=np.arange(Nc)*H; Pj,_=B(Nc,sj)
  aj=h**p*np.sin(k*sj); cx=np.linalg.solve(Pj,-aj*np.sin(sj));cy=np.linalg.solve(Pj,aj*np.cos(sj))
  n=np.c_[np.cos(s),np.sin(s)];t=np.c_[-np.sin(s),np.cos(s)]
  def dn(cx,cy):
    v=np.c_[P@cx,P@cy];d=np.c_[D@cx,D@cy]; return (d*n).sum(1)+(v*t).sum(1),(d*t).sum(1)-(v*n).sum(1)
  f,_=dn(cx,cy)
  # minimise normal with tangential H1 error <= few %: weight
  T0=np.c_[t[:,:1]*P,t[:,1:]*P];T1=np.c_[t[:,:1]*D-n[:,:1]*P,t[:,1:]*D-n[:,1:]*P];M=np.c_[n[:,:1]*D+t[:,:1]*P,n[:,1:]*D+t[:,1:]*P]
  q=np.sqrt(ws)[:,None]; e=.1
  A=np.r_[M*q,e*T1*q,e*T0*q]; c=np.linalg.lstsq(A,np.r_[0*s,e*da*q[:,0],e*a*q[:,0]],rcond=None)[0]
  return nm(np.hypot(a,0)+0)if 0 else np.hypot(nm(a),nm(da)),nm(a*da/np.sqrt(1+a*a)),nm(f),nm(M@c),nm(T1@c)/nm(da)
for name,p,kf in(('tool k=2 p=1',1,lambda h:2),('p=2',2,lambda h:round(1/h)),('p=2.5',2.5,lambda h:round(1/h))):
  T=np.array([go(N,p,kf) for N in(48,96,192,384)]); print(name)
  for j,l in enumerate(('S_H1','d nu','d(sig.n) interp','d(sig.n) min','kept tangential ratio')): print('  ',l,' '.join(f'{v:.2e}' for v in T[:,j]),np.round(np.log2(T[:-1,j]/T[1:,j]),2))
