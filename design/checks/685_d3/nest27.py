import itertools, random, sys
from nest26 import *
random.seed(27)
def rows(a,b,A,tabs,J):
    R=[]
    for S in tabs: R+=[r for r in eqs(a,b,A,S,J)]
    u={tuple(sorted(r.items())) for r in R}; return [dict(k) for k in u]
def pred(a,b,ty,tabs,P,K):
    D=[t for t in range(K) if ty[t]=='D']; X=[]
    for t in D:
        g=gs(a,b,t); X.append(g[0])
        if b!=2*a: X+=g[1:]; continue
        if t-1>=0 and ty[t-1]=='A':                      # g2*：V1（列、角 t は行から）= H2（自由な角 t-1 から）
            n=P[t]; m=P[t-1]; r=comb((1,g[1]),); r=comb((-6,g[1]),)
            c1={(n[0],n[1]-1-5+k):c for k,c in enumerate(lag(7))}; h2={(m[0]-5+k,m[1]):c for k,c in enumerate(lag(7))}
            X.append(comb((1,r),(1,c1),(-1,h2)))
            assert abs(X[-1][m])==21
        else: X.append(g[1])
        up=ty[t+1] if t+1<K else 'O'
        if up=='O' or (up=='D' and any(P[t] in S and P[t+1] not in S for S in tabs)): X.append(g[2])
    return X
tot=bad=0
for a,b in ((1,2),(1,3),(2,3),(1,4),(3,4),(2,5),(3,5),(4,5),(3,7)):
    K=4; J=outs(a,b,range(K)); P=[(t*b,-t*a) for t in range(K)]; n=e=0
    for ty in itertools.product('ODA',repeat=K):
        D=[P[i] for i in range(K) if ty[i]=='D']
        if not D: continue
        A={P[i] for i in range(K) if ty[i]=='A'}; sub=[set(s) for m in range(len(D)+1) for s in itertools.combinations(D,m)]
        for _ in range(6):
            tb=[random.choice(sub) for _ in range(4)]
            if any(not any(d in s for s in tb) or all(d in s for s in tb) for d in D): continue
            tabs=[A|s for s in tb]; R=rows(a,b,A,tabs,J); X=pred(a,b,ty,tabs,P,K); r=(rank(R),rank(X),rank(R+X)); n+=1
            if len(set(r))>1:
                e+=1
                if e<4: print('  外れ',(a,b),''.join(ty),[sorted(P.index(q) for q in s) for s in tb],r)
    print((a,b),'組',n,'例外',e,flush=True); tot+=n; bad+=e
print('合計',tot,'例外',bad)
# 45 度
a=b=1; K=5; P=[(t,-t) for t in range(K)]; J=[q for q in outs(1,1,range(-1,K+1))]; row0=lambda t:{}
g1=comb((1,{(0,-5+k):c for k,c in enumerate(lag(6))}),); 
def g45(t):
    n=(t,-t); T=set(); S={n}; R=[]
    for j in ((t,-t+1),(t+1,-t+1)):
        r={q:-c for q,c in ({(t,-t-5+k):c for k,c in enumerate(lag(6))} if j[0]==t else {(t+1,-t-1-5+k):c for k,c in enumerate(lag(7))}).items()}; add(r,j,1); R.append(red(1,1,r,set()))
    return R
G=[x for t in range(-3,K+4) for x in g45(t)]; rg=rank(G); n=e=z=0
for ty in itertools.product('ODA',repeat=K):
    A={P[i] for i in range(K) if ty[i]=='A'}; D=[P[i] for i in range(K) if ty[i]=='D']
    for m in range(len(D)+1):
        for s in itertools.combinations(D,m):
            S=A|set(s); R=eqs(1,1,set(),S,J); n+=1; e+= rank(G+R)>rg
            for j in J:
                if j in S: continue
                gov=[(j[0]-1,j[1]),(j[0],j[1]-1),(j[0]-2,j[1]),(j[0],j[1]-2),j]
                if not any(q in D for q in gov) and eqs(1,1,A,S,[j]) and not any(q in D for q in tie(1,1,S,j)[0]): z+=1
print('45 度：表',n,'g の空間の外',e,'D に触れない節点の式',z)
