import sys; sys.path.insert(0,'../m45'); sys.path.insert(0,'../m44')
from p import form,sup
import numpy as np
G={n:np.polynomial.legendre.leggauss(n) for n in(8,24,30,40)}
def seg(a,b,n): g,w=G[n]; return (a+b)/2+(b-a)/2*g,(b-a)/2*w
def inner(ts,ws,lo,hi,n,swap=False):
  X,Y,W=[],[],[]
  for t,wt in zip(ts,ws):
    a,b=lo(t),hi(t)
    if b<=a: continue
    s,w=seg(a,b,n); X+=[t]*n; Y+=list(s); W+=list(wt*w)
  X,Y,W=map(np.array,(X,Y,W)); return (Y,X,W) if swap else (X,Y,W)
def cat(L): L=[l for l in L if len(l[0])]; return tuple(np.concatenate(z) for z in zip(*L)) if L else (np.zeros(0),)*3
class XC:  # x=1-d cos(k(y-y0)+f)
  def __init__(s,d,k,y0,f): s.d,s.k,s.y0,s.f=d,k,y0,f
  def __call__(s,y): return 1-s.d*np.cos(s.k*(y-s.y0)+s.f)
def cross(X,c):
  x=X(.5)
  for _ in range(80): x=X(c(x))
  return x,c(x)
def S(X,c,n,xl=0.):   # region under y<c(x), both sides of x=X(y); diagonal split
  xs,cs=cross(X,c); out=[]
  br=np.unique([xl,max(xl,xs-cs),xs])
  for a,b in zip(br[:-1],br[1:]): out.append(inner(*seg(a,b,n),lambda x:max(0,cs-(xs-x)),c,n))
  br=np.unique([0,max(0,cs-(xs-xl)),cs])
  for a,b in zip(br[:-1],br[1:]): out.append(inner(*seg(a,b,n),lambda y:max(xl,xs-(cs-y)),X,n,True))
  br=np.unique([xs,min(1,xs+cs),1])
  for a,b in zip(br[:-1],br[1:]): out.append(inner(*seg(a,b,n),lambda x:max(0,cs-(x-xs)),c,n))
  br=np.unique([0,max(0,cs-(1-xs)),cs])
  for a,b in zip(br[:-1],br[1:]): out.append(inner(*seg(a,b,n),X,lambda y:min(1,xs+(cs-y)),n,True))
  return cat(out)
def N(X,c,n,xl=0.):   # one direction: inner y, outer x
  xs,cs=cross(X,c); d,k,y0,f=X.d,X.k,X.y0,X.f; out=[]
  ym=y0-f/k; e=[xl,X(0.),xs,1.]+([X(ym)] if 0<ym<cs else [])
  # left: X(y)>x
  L=np.unique([v for v in e if v<=max(X(0.),xs)+1e-15]); R=np.unique([v for v in e if v>=min([X(0.),xs]+([X(ym)] if 0<ym<cs else []))-1e-15])
  def ivs(x,left):
    top=c(x); q=(1-x)/d
    if q>=1: return [(0,top)] if left else []
    a=np.arccos(q); lo,hi=y0+(-a-f)/k,y0+(a-f)/k   # inside |arg|<a : cos>q : X<x : right
    r=(max(0,lo),min(top,hi))
    if not left: return [r]
    return [(0,min(top,lo)),(max(0,hi),top)]
  for P,left in((L,True),(R,False)):
    for a,b in zip(P[:-1],P[1:]):
      ts,ws=seg(a,b,n)
      for j in(0,1):
        out.append(inner(ts,ws,lambda x:(ivs(x,left)+[(0,0)]*2)[j][0],lambda x:(ivs(x,left)+[(0,0)]*2)[j][1],n))
  return cat(out)
def full(rule,d,k,f,n):
  X=XC(d,k,.4,f); Yc=XC(d,k,.3,f)
  a=rule(X,Yc,n); # below
  Xr=XC(d,k,.6,-f); b=rule(Xr,lambda x:1-Yc(x),n)  # above, reflected y->1-y
  return cat([a,(b[0],1-b[1],b[2])])
if __name__=='__main__':
  k=2*np.pi/24
  for ru in(N,S):
    r=full(ru,1e-15,k,0,24); print('tool d~0',ru.__name__,abs(r[2].sum()-1))
  for f in(0,.3,1):
    for ru in(N,S):
      T=[]
      for NN in(24,48,96,192):
        d,k=1.8/NN,2*np.pi/NN; ref=form(*full(S,d,k,f,40)); 
        T.append([sup(form(*full(ru,d,k,f,n)),ref) for n in(8,24,30)])
      T=np.array(T); print('phi',f,ru.__name__,'n=8',[f'{v:.1e}' for v in T[:,0]],'slope',np.round(np.log2(T[:-1,0]/T[1:,0]),2),'n=24',[f'{v:.1e}' for v in T[:,1]],np.round(np.log2(T[:-1,1]/T[1:,1]),2),'n=30',[f'{v:.0e}' for v in T[:,2]],flush=True)
