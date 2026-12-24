import numpy as np,scipy.linalg as sl,sys
from numpy.polynomial import legendre as Lg
G={n:Lg.leggauss(n) for n in (6,7,8,10,12,14,16,20,24,30,40)}
def basis(x,y):  # orthonormal on [0,1]^2 : comps deg(4,5) and (5,4); use Q5,5 scalar superset
  X=Lg.legvander(2*x-1,5)*np.sqrt(2*np.arange(6)+1); Y=Lg.legvander(2*y-1,5)*np.sqrt(2*np.arange(6)+1)
  return X,Y
def form(x,y,w):
  X,Y=basis(x,y); a=(X[:,:5,None]*Y[:,None,:]).reshape(len(x),-1); b=(X[:,:,None]*Y[:,None,:5]).reshape(len(x),-1)
  return a.T@(w[:,None]*a),b.T@(w[:,None]*b)
class Conf:
  def __init__(s,r,D,cx,cy,b,inside,flat=False): s.__dict__.update(r=r,D=D,cx=cx,cy=cy,b=b,ins=inside,flat=flat); s.build()
  def c(s,x): return s.cy+(0.3*(x-s.cx) if s.flat else np.sqrt(s.r**2-(x-s.cx)**2))
  def dl(s,x,y): return s.D*np.sin((x+.7*y)/s.r+s.b)
  def Y(s,x,v,f):   # y + f*dl = v
    y=np.full_like(x,v,dtype=float)
    for _ in range(12): y=v-f*s.dl(x,y)
    return y
  def lines(s): return [lambda x,v=v,f=f:s.Y(x,v,f) for v in(0.,1.) for f in(0,.5,1)]+[s.c]
  def build(s):
    L=s.lines(); lo,hi=-s.D,1-s.D
    br=[lo,hi]+[v-f*s.D for v in(0.,1.) for f in(0,.5)]
    if not s.flat:
      g=np.linspace(lo,hi,401)
      for i in range(len(L)):
        for j in range(i):
          d=L[i](g)-L[j](g); k=np.where(d[:-1]*d[1:]<0)[0]
          a,bb=g[k].copy(),g[k+1].copy()
          if len(k):
            fa=L[i](a)-L[j](a)
            for _ in range(50):
              m=(a+bb)/2;fm=L[i](m)-L[j](m);t=fa*fm>0;a=np.where(t,m,a);bb=np.where(t,bb,m)
            br+=list((a+bb)/2)
    br=np.unique([b for b in br if lo<=b<=hi]); s.br=br[np.r_[True,np.diff(br)>1e-13]]
  def rule(s,ni,no):
    gx,wx=G[no];gy,wy=G[ni];a=s.br[:-1];h=np.diff(s.br)
    x=(a[:,None]+h[:,None]*(gx+1)/2).ravel();w=(h[:,None]*wx/2).ravel()
    V=np.sort(np.array([l(x) for l in s.lines()]),0); lo=s.Y(x,0.,1);hi=s.Y(x,1.,1);c=s.c(x)
    if s.ins: hi=np.minimum(hi,c)
    else: lo=np.maximum(lo,c)
    V=np.clip(V,lo,np.maximum(lo,hi)); ln=np.diff(V,axis=0)
    y=V[:-1,:,None]+ln[:,:,None]*(gy+1)/2; W=ln[:,:,None]*wy/2*w[None,:,None]; xx=np.broadcast_to(x[None,:,None],y.shape)
    k=W>0; xx,y,W=xx[k],y[k],W[k]
    return xx+s.D,y+s.dl(xx,y),W
  def F(s,ni,no): return form(*s.rule(ni,no))
sup=lambda A,B:max(np.abs(np.linalg.eigvalsh(a-b)).max() for a,b in zip(A,B))
if __name__=='__main__':
  rng=np.random.default_rng(5)
  t=Conf(20,0.,.4,.5,0.,True,True); print('tool flat D=0',[f"{sup(t.F(n,n),t.F(40,40)):.1e}" for n in(8,12,16)])
  cases=[(24,6,.075),(48,12,.0375),(72,18,.025),(128,32,.014),(24,3,.075),(24,1.5,.075)]
  R=[(8,8),(10,10),(12,12),(14,14),(16,16),(24,24),(8,12),(8,14),(8,16),(8,20),(8,24),(30,30)]
  print('rules',R)
  for N,r,D in cases:
    M=np.zeros(len(R)); npt=[];cnt=0
    while cnt<300:
      an=rng.uniform(-.75,.75) if cnt%2 else rng.uniform(-1,1)*1.5/r
      if abs(an)>.75: an=rng.uniform(-.1,.1)
      px,py=rng.uniform(0,1,2); cx=px-r*np.sin(an);cy=py-r*np.cos(an)
      xs=np.linspace(-D,1-D,50)
      if np.any((xs-cx)**2>=.6*r*r): 
        if r>=3 : continue
        if np.any((xs-cx)**2>=.9*r*r): continue
      C=Conf(r,D,cx,cy,rng.uniform(0,6.28),bool(cnt%4<2)); tst=C.rule(6,6)[2]
      if tst.sum()<1e-9: continue
      ref=C.F(40,40)
      if ref[0].trace()<1e-12: continue
      M=np.maximum(M,[sup(C.F(*q),ref) for q in R]); npt.append(len(C.rule(8,8)[0])/64); cnt+=1
    print((N,r,D),' '.join(f'{q[0]}x{q[1]}:{m:.1e}' for q,m in zip(R,M)),'pieces mean/max',np.mean(npt).round(1),max(npt),flush=True)
