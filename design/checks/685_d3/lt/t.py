import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.interpolate import BSpline
a=1/60
b=BSpline.basis_element(np.arange(-3,4.),extrapolate=False)
b1,b2,b3=b.derivative(1),b.derivative(2),b.derivative(3)
z=lambda f,x:np.nan_to_num(f(x))
ph=lambda x:z(b,x)+a*z(b2,x); dph=lambda x:z(b1,x)+a*z(b3,x)
g,w=leggauss(10);g=(g+1)/2;w=w/2
def mats(N):
  sg=(np.arange(N)[:,None]+g).ravel();W=np.tile(w,N)
  d=(sg[:,None]-np.arange(N)+N/2)%N-N/2
  return sg,W,ph(d),dph(d)
A,B=1.2,1/1.2
# arclength param via Fourier-fine inversion
M=4096;t=2*np.pi*np.arange(M+1)/M
sp=np.sqrt((A*np.sin(t))**2+(B*np.cos(t))**2)
c=np.fft.rfft(sp[:-1])/M;L=2*np.pi*c[0].real
k=np.arange(1,60)
S=lambda t:c[0].real*t+sum(2*((c[j]/(1j*j))*(np.exp(1j*j*t)-1)).real for j in k)
def T(s):
  t=s/L*2*np.pi
  for _ in range(30): t=t-(S(t)-s)/np.sqrt((A*np.sin(t))**2+(B*np.cos(t))**2)
  return t
def pos(t):return np.stack([A*np.cos(t),B*np.sin(t)],-1)
def nor(t):
  n=np.stack([B*np.cos(t),A*np.sin(t)],-1);return n/np.linalg.norm(n,axis=-1)[...,None]
def u(X):x,y=X.T;return np.stack([np.sin(x)*np.cos(y)+.3*y,-np.cos(x)*np.sin(y)+.5*x],-1)
R={}
for N in(24,48,96,192,384):
  sg,W,F,D=mats(N);H=L/N;j=np.arange(N)
  th=lambda x:.1*H*(2/np.pi)*np.sin(np.pi*x/2)
  C=ph((j[:,None]-j+N/2)%N-N/2)
  def P(f,rho):
    G=F.T*(W*rho);return f-F @ np.linalg.solve(G @ F,G @ f)
  nm=lambda f,rho:np.sqrt((W*rho) @ f**2)
  s1=sg*H+F @ np.linalg.solve(C,th(j)); r1=H+D @ np.linalg.solve(C,th(j))
  t1=T(s1);v=[]
  f=(u(pos(t1))*nor(t1)).sum(1);v.append(nm(P(f,r1),r1))
  X=np.linalg.solve(C,pos(T(j*H+th(j))));Y=F @ X;Z=D @ X;r=np.hypot(*Z.T);n=np.stack([Z[:,1],-Z[:,0]],-1)/r[:,None]
  f=(u(Y)*n).sum(1);v.append(nm(P(f,r),r))
  s3=sg*H+th(sg);r3=H*(1+.1*np.cos(np.pi*sg/2));t3=T(s3)
  f=(u(pos(t3))*nor(t3)).sum(1);v.append(nm(P(f,r3),r3))
  tY=np.arctan2(Y[:,1]/B,Y[:,0]/A);f=(u(Y)*nor(tY)).sum(1);v.append(nm(P(f,r),r))
  R[N]=np.array(v)
  print(N,*['%.2e'%q for q in v],*( ['%.2f'%q for q in np.log2(R[N//2]/R[N])] if N>24 else []))
# B
M=256;s=2*np.pi*np.arange(M)/M;K=np.fft.fftfreq(M,1/M)
d=lambda f:np.fft.ifft(1j*K*np.fft.fft(f)).real
def nu(e,D):
  t=np.stack([-np.sin(s),np.cos(s)],-1);n0=np.stack([np.cos(s),np.sin(s)],-1)
  X=n0*(1+e*np.cos(3*s))[:,None]+e*(np.sin(3*s)+.4*np.cos(2*s))[:,None]*t
  Xs=np.stack([d(X[:,0]),d(X[:,1])],-1);n=np.stack([Xs[:,1],-Xs[:,0]],-1)/np.hypot(*Xs.T)[:,None]
  Y=np.stack([np.cos(s+D),np.sin(s+D)],-1);return ((X-Y)*n).sum(1)
for e,D in((1e-3,1e-5),(1e-4,1e-6)):
  v0=nu(e,0);dv=(nu(e,D)-v0)/D;Kn=-d(d(v0));xt=e*(np.sin(3*s)+.4*np.cos(2*s))
  print('B',(Kn @ dv)/(Kn @ xt),(Kn @ dv)/(Kn @ v0))
# C
def sym(th):
  J=np.arange(-40,41);x=th+2*np.pi*J;f=np.sinc(x/2/np.pi)**6*(1-a*x*x);m=(f*f).sum()
  # E: phi_E=x phi(x) -> i f'(x)
  h=1e-5;ff=lambda y:np.sinc(y/2/np.pi)**6*(1-a*y*y);fp=(ff(x+h)-ff(x-h))/2/h
  return (x*f*f).sum()/m,(x*f*fp).sum()/m,m
for N in(48,96,192,384):
  H=2*np.pi/N;o=[]
  for m in(0,1,2,4,8):
    r,dd,_=sym(np.pi-2*np.pi*m/N);o+=[r/H,abs(dd)]
  print('C',N,' r:',*['%.4g'%q for q in o[::2]],' d:',*['%.3g'%q for q in o[1::2]],' cap 2|d|/r (H1/Q order):',*['%.3g'%(2*o[2*i+1]/abs(o[2*i])) for i in(1,2,3,4)])
