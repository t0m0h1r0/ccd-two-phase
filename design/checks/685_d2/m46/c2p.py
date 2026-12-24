from c import *
def GE(full,K,mode=False):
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
  return G,E,nod,P
