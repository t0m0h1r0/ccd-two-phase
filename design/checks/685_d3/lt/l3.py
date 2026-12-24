import numpy as np
for C in(1,4):
 pr=None
 for N in(32,64,128,256,512):
  h=1/N;n=np.arange(1,int(.5*N*N)+1);t=n*h*h;x=np.arange(-N//2,N//2+1)*h
  z0=0.
  # ∫s(x-z0+(s-.2)^2)ds
  g=lambda t:t**4/4-.4*t**3/3+.04*t**2/2
  d=C*np.minimum(h**2.5*t**.25,h**4*t**-.75);tot=0;mid=0
  y0=-g(.2)
  for xj in x:
    y=.3*xj+y0+(xj-z0)*t*t/2+g(t)
    r=np.abs(y-h*np.round(y/h));k=int((r<=d).sum());f=np.floor(y/h);k+=int((np.abs(np.diff(f))).sum())
    tot+=k
    if xj==0: mid=k
  print(C,N,tot,'x h^2 = %.4g'%(tot*h*h),'mid',mid,'%.4g'%(mid*h*h),'' if pr is None else 'ratio %.2f'%(tot*h*h/pr));pr=tot*h*h
