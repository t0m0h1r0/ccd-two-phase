import numpy as np
# B
M=256;s=2*np.pi*np.arange(M)/M;K=np.fft.fftfreq(M,1/M)
d=lambda f:np.fft.ifft(1j*K*np.fft.fft(f)).real
def nu(e,D):
  t=np.stack([-np.sin(s),np.cos(s)],-1);n0=np.stack([np.cos(s),np.sin(s)],-1)
  X=n0*(1+e*np.cos(3*s))[:,None]+e*(np.sin(3*s)+.7*np.cos(3*s))[:,None]*t
  Xs=np.stack([d(X[:,0]),d(X[:,1])],-1);n=np.stack([Xs[:,1],-Xs[:,0]],-1)/np.hypot(*Xs.T)[:,None]
  Y=np.stack([np.cos(s+D),np.sin(s+D)],-1);return ((X-Y)*n).sum(1)
for e,D in((1e-3,1e-5),(1e-4,1e-6)):
  v0=nu(e,0);dv=(nu(e,D)-v0)/D;Kn=-d(d(v0));xt=e*(np.sin(3*s)+.7*np.cos(3*s))
  print('B',(Kn@dv)/(Kn@xt),(Kn@dv)/(Kn@v0))
# C
