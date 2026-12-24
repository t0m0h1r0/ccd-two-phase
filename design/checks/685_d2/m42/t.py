import numpy as np
from scipy.interpolate import BSpline
from numpy.polynomial.legendre import leggauss
R=.25
def basis(Nc,k,q=8):
    # periodic uniform B-spline, values/derivs at Gauss points (sigma)
    x,w=leggauss(q); s=(np.arange(Nc)[:,None]+(x+1)/2).ravel(); W=np.tile(w/2,Nc)
    b=BSpline.basis_element(np.arange(k+2)-(k+1)/2,extrapolate=False); db=b.derivative()
    d=(s[:,None]-np.arange(Nc)+Nc/2)%Nc-Nc/2
    nod=(np.arange(Nc)[:,None]-np.arange(Nc)+Nc/2)%Nc-Nc/2
    f=lambda g,z:np.nan_to_num(g(z))
    return s,W,f(b,d),f(db,d),f(b,nod)
for k in (3,5):
  print('degree',k)
  for p in (1,2):
    old=None
    for N in (48,96,192,384):
      Nc=2*N//3; h=1/N; s,W,B,D,M=basis(Nc,k); th=2*np.pi*np.arange(Nc)/Nc
      n=np.c_[np.cos(th),np.sin(th)]; t=np.c_[-np.sin(th),np.cos(th)]
      C=np.linalg.solve(M,R*n); X=B@C; Xp=D@C; J=np.hypot(*Xp.T); T=Xp/J[:,None]; nn=np.c_[T[:,1],-T[:,0]]
      nr=lambda f:np.sqrt(np.sum(W*J*f**2))
      def meas(vec):
        S=np.linalg.solve(M,vec); sg=B@S; sp=D@S
        # derivative of sg.n : n' from spline second derivative -> use angle derivative numerically exact enough: n'=kappa J T, kappa~1/R
        a=(sg*nn).sum(1); at=(sg*T).sum(1)
        dn=((sp*nn).sum(1)+J/R*at)/J; dt=((sp*T).sum(1)-J/R*a)/J
        Y=X+sg; Yp=Xp+sp; r=np.hypot(*Y.T); dr=(Y*Yp).sum(1)/r/J
        return nr(dn)+nr(a),nr(dt)+nr(at),nr(dr)
      e=h**p; q=e*np.cos(2*th)
      s_n,St,E=meas(q[:,None]*t); s0=meas(0*t)[2]; c=meas(q[:,None]*n)[2]
      thg=2*np.pi*s/Nc; th2=nr(-(e*e/(2*R))*2*np.sin(4*thg)/R)
      v=np.array([s_n,St,E,c]); o='' if old is None else np.round(np.log2(old/v),2)
      print(f'eps=h^{p} N={N} s_n={s_n:.2e} St={St:.2e} E={E:.3e} E/2nd={E/th2:.4f} zero={s0:.1e} normal={c:.2e}',o); old=v
  for N in (48,96,192):
    Nc=2*N//3; s,W,B,D,M=basis(Nc,k); th=2*np.pi*np.arange(Nc)/Nc
    n=np.c_[np.cos(th),np.sin(th)]; t=np.c_[-np.sin(th),np.cos(th)]
    J=2*np.pi*R/Nc; g=2*np.pi*s/Nc; N_=np.c_[np.cos(g),np.sin(g)]; T_=np.c_[-np.sin(g),np.cos(g)]; sq=np.sqrt(W*J)
    row=[]
    for m in (2,Nc//8,Nc//4,3*Nc//8):
      q=np.cos(m*th)
      d=lambda S:((D@S*N_).sum(1)/J+(B@S*T_).sum(1)/R)*sq
      A=np.stack([d(np.eye(Nc)[i][:,None]*n) for i in range(Nc)],1); b=d(q[:,None]*t)
      x=np.linalg.lstsq(A,-b,rcond=None)[0]; res=np.linalg.norm(A@x+b)
      S=q[:,None]*t; dq=np.linalg.norm(((D@S*T_).sum(1)/J-(B@S*N_).sum(1)/R)*sq)
      row.append(res/dq/J)
    print('N',N,'min/|dq|/H',np.array2string(np.array(row),precision=3))
