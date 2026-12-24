import sys; sys.path.insert(0,'../m45')
from p import basis,form,sup,G
import numpy as np
def A(e,n):
  g,w=G[n]; br=np.unique([0,.16*e,.36*e,1]) ; X=[];Y=[];W=[]
  for a,b in zip(br[:-1],br[1:]):
    for t,wt in zip((a+b)/2+(b-a)/2*g,(b-a)/2*w):
      y0=e*(t-.3)**2; q=np.sqrt(max(t/e,0)); iv=[]
      # allowed y: |y-.4|<=q
      lo,hi=max(y0,.4-q),min(1,.4+q)
      if hi>lo: X+= [t]*n; Y+=list((lo+hi)/2+(hi-lo)/2*g); W+=list(wt*(hi-lo)/2*w)
  return form(*map(np.array,(X,Y,W)))
def B(e,n):
  g,w=G[n]; s,t=np.meshgrid((g+1)/2,(g+1)/2,indexing='ij'); ww=np.outer(w,w)/4
  # corner: intersection of left & bottom
  x0=y0=0.
  for _ in range(60): x0,y0=e*(y0-.4)**2,e*(x0-.3)**2
  xt=e*.36; yr=e*.49   # left-top corner (xt,1), bottom-right (1,yr)
  yl=y0+(1-y0)*t; Lx=e*(yl-.4)**2; xb=x0+(1-x0)*s; By=e*(xb-.3)**2
  Rx,Ry=1.,yr+(1-yr)*t; Tx,Ty=xt+(1-xt)*s,1.
  bx=(1-s)*(1-t)*x0+s*(1-t)*1+(1-s)*t*xt+s*t; by=(1-s)*(1-t)*y0+s*(1-t)*yr+(1-s)*t+s*t
  x=(1-s)*Lx+s*Rx+(1-t)*xb+t*Tx-bx; y=(1-s)*yl+s*Ry+(1-t)*By+t*Ty-by
  dLx=2*e*(yl-.4)*(1-y0); dBy=2*e*(xb-.3)*(1-x0)
  xs=-Lx+Rx+(1-t)*(1-x0)+t*(1-xt)-(-(1-t)*x0+(1-t)-t*xt+t); ys=-yl+Ry+(1-t)*dBy-(-(1-t)*y0+(1-t)*yr)
  xt_=(1-s)*dLx-xb+Tx-(-(1-s)*x0-s+(1-s)*xt+s); yt=(1-s)*(1-y0)+s*(1-yr)-By+Ty-(-(1-s)*y0-s*yr+(1-s)+s)
  J=xs*yt-xt_*ys
  return form(x.ravel(),y.ravel(),(ww*J).ravel())
for e in(1e-2,1e-3,1e-4):
  r=B(e,40); print(e,'A',[f'{sup(A(e,n),r):.1e}' for n in(8,12,24,40)],'B',[f'{sup(B(e,n),r):.1e}' for n in(8,12,24,30)])
