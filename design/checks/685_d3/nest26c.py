import itertools, numpy as np, sys
from nest26 import *
def uniq(R):
    s=set()
    for r in R:
        k=tuple(sorted(r.items())); s.add(min(k,tuple((q,-c) for q,c in k)))
    return [dict(k) for k in s]
def smin(R):                                            # 行の空間の正規直交でなく、独立な組を貪欲に（QR の軸選び）選んだ時の最小の特異値
    N=sorted({q for r in R for q in r}); ix={q:i for i,q in enumerate(N)}; M=np.zeros((len(R),len(N)))
    for i,r in enumerate(R):
        n=math.sqrt(sum(c*c for c in r.values()))
        for q,c in r.items(): M[i,ix[q]]=c/n
    W=M.copy(); pick=[]
    while True:
        l=(W*W).sum(1); i=int(l.argmax())
        if l[i]<1e-12: break
        pick.append(i); u=W[i]/math.sqrt(l[i]); W-=np.outer(W@u,u); W-=np.outer(W@u,u)
    return np.linalg.svd(M[pick],compute_uv=False)[-1],len(pick)
for a,b in ((1,2),(1,3),(2,3),(3,4),(3,5),(2,5)):
    K=5 if len(sys.argv)<2 else int(sys.argv[1]); J=outs(a,b,range(K)); P=[(t*b,-t*a) for t in range(K)]; worst=(9,);n=0; mix=(9,)
    for ty in itertools.product('ODA',repeat=K):
        D=[P[i] for i in range(K) if ty[i]=='D']
        if not D: continue
        A={P[i] for i in range(K) if ty[i]=='A'}; R=[]
        for m in range(1,len(D)+1):
            if m not in (1,len(D)): continue
            for s in itertools.combinations(D,m): R+=eqs(a,b,A,A|set(s),J)
        R=uniq(R)
        if not R: continue
        n+=1; v,k=smin(R); worst=min(worst,(v,''.join(ty),k,len(R)))
        if A: mix=min(mix,(v,''.join(ty),k,len(R)))
    print((a,b),'型',n,'独立な組の σ の最小 %.4f %s 階数 %d 行 %d'%worst,'| ずっと中が在る型だけ %.4f %s'%mix[:2],flush=True)
