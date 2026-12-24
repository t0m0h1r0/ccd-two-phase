import sys,numpy as np,scipy.linalg as sl,contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
  import sympy as sp
  src=open("EXT_A/scratch-ba/a14.py").read().split("L = sp.Matrix")[0]; ns={}; exec(src,ns); F=ns["F"]
# basis a=0..5 on cell c : node c-2+a, value poly in local x
Pn=[np.poly1d([float(sp.Rational(F[p,a])) for p in range(5,-1,-1)]) for a in range(6)]
g,w=np.polynomial.legendre.leggauss(7); g=(g+1)/2;w=w/2
B=np.array([p(g) for p in Pn]);D=np.array([p.deriv()(g) for p in Pn])
VX=np.einsum('ip,jq->ijpq',B,D).reshape(36,-1); VY=np.einsum('ip,jq->ijpq',D,B).reshape(36,-1)
W=np.outer(w,w).ravel(); s=np.sqrt(W); V=np.hstack([VX*s,-VY*s]); GC=V @ V.T   # cell gram
LAM=[1,63,321,1023]
def lag(t): return np.array([np.prod([(t-b)/(a-b) for b in range(6) if b!=a]) for a in range(6)],float)
LG={t:lag(t) for t in range(-3,9)}
d=lambda j,l:max(l-j,j-l-5,0)
def C2(full,K,mode=False):
  # full: dict-like function(a,b)->bool
  memo={}
  def fu(a,b):
    if (a,b) not in memo: memo[a,b]=bool(full(a,b))
    return memo[a,b]
  fr={}
  def free(i,j):
    if (i,j) not in fr: fr[i,j]=any(fu(a,b) for a in range(i-3,i+3) for b in range(j-3,j+3))
    return fr[i,j]
  a,b=K; ties=[]; rd=set()
  for i in range(a-2,a+4):
    for j in range(b-2,b+4):
      if free(i,j): t={(i,j):1.}
      else:
        best=min(((LAM[d(i,x)]*LAM[d(j,y)],d(i,x)+d(j,y),x,y) for x in range(i-8,i+4) for y in range(j-8,j+4) if d(i,x)<4 and d(j,y)<4 and all(free(x+p,y+q) for p in range(6) for q in range(6))),default=None)
        if best is None: return None
        x,y=best[2:]; wx,wy=LG[i-x],LG[j-y]; t={(x+p,y+q):wx[p]*wy[q] for p in range(6) for q in range(6)}
      ties.append(t); rd|={n for n,v in t.items() if v!=0}
  P=sorted({(p,q) for (i,j) in rd for p in range(i-3,i+3) for q in range(j-3,j+3) if fu(p,q)})
  nod=sorted({(p-2+i,q-2+j) for p,q in P for i in range(6) for j in range(6)}|rd); ix={n:k for k,n in enumerate(nod)}
  G=np.zeros((len(nod),)*2)
  for p,q in P:
    I=[ix[p-2+i,q-2+j] for i in range(6) for j in range(6)]; G[np.ix_(I,I)]+=GC
  E=np.zeros((36,len(nod)))
  for k,t in enumerate(ties):
    for n,v in t.items():
      if v!=0: E[k,ix[n]]+=v
  A=(E.T @ V); G=G[1:,1:]; A=A[1:]      # constant removed
  L=sl.cholesky(G,lower=True); Y=sl.solve_triangular(L,A,lower=True); U,S,Vt=np.linalg.svd(Y,full_matrices=False)
  if mode: 
    c=sl.solve_triangular(L.T,U[:,:6],lower=False); c=np.vstack([np.zeros(6),c]); return S**2,E @ c,len(P)
  return S[0]**2
def circle(r,cx,cy,inside):
  def near(a,b): return np.hypot(max(a-cx,cx-a-1,0),max(b-cy,cy-b-1,0))
  def far(a,b): return max(np.hypot(p-cx,q-cy) for p in(a,a+1) for q in(b,b+1))
  if inside: return (lambda a,b:far(a,b)<=r),(lambda a,b:near(a,b)<r)
  return (lambda a,b:near(a,b)>=r),(lambda a,b:far(a,b)>r)
def plane(t,o):
  n=np.array([np.sin(t),np.cos(t)]); f=lambda p,q:n[0]*p+n[1]*q-o
  return (lambda a,b:max(f(p,q) for p in(a,a+1) for q in(b,b+1))<=0),(lambda a,b:min(f(p,q) for p in(a,a+1) for q in(b,b+1))<0)
def sig(full,K): return tuple(full(K[0]+x,K[1]+y) for x in range(-9,10) for y in range(-9,10))
seen={}
def scan(full,act,cells):
  best=(0,None)
  for K in cells:
    if act(*K) and not full(*K):
      k=sig(full,K)
      if k not in seen: seen[k]=C2(full,K)
      if seen[k] is None: return (np.inf,K)
      if seen[k]>best[0]: best=(seen[k],K)
  return best
