import math, itertools, numpy as np, sys
from fractions import Fraction as F
def lag(t): return [int(math.prod((F(t-m,k-m) for m in range(6) if m!=k),start=F(1))) for k in range(6)]
LG={d:lag(5+d) for d in (1,2,3)}
def add(r,q,c):
    v=r.get(q,0)+c
    if v: r[q]=v
    else: r.pop(q,None)
def tie(a,b,S,j):                                       # 式 j = Σ、中 = σ<0 か S
    x,y=j; I=lambda q:(a*q[0]+b*q[1]<0) or q in S
    for d in (1,2,3):
        if I((x-d,y)): return {(x-d-5+k,y):c for k,c in enumerate(LG[d])},'H%d'%d
        if I((x,y-d)): return {(x,y-d-5+k):c for k,c in enumerate(LG[d])},'V%d'%d
    raise RuntimeError(j)
def red(a,b,r,S):                                       # 中でない節点を表 S の式で消す
    r=dict(r)
    while True:
        o=[q for q in r if a*q[0]+b*q[1]>=0 and q not in S]
        if not o: return r
        for q in o:
            c=r.pop(q)
            for p,v in tie(a,b,S,q)[0].items(): add(r,p,c*v)
def outs(a,b,ts):                                       # 線の角 t の近くの外の節点
    s=set()
    for t in ts:
        for i in range(-9,10):
            for k in range(-9,10):
                q=(t*b+i,-t*a+k)
                if 0<=a*q[0]+b*q[1]<=a+b: s.add(q)
    return s
def eqs(a,b,base,S,J):                                  # 表 S の式を、表 base で縮めた物
    R=[]
    for j in J:
        if j in S: continue
        r={q:-c for q,c in tie(a,b,S,j)[0].items()}; add(r,j,1); r=red(a,b,r,base)
        if r: R.append(r)
    return R
def rank(R):
    if not R: return 0
    N=sorted({q for r in R for q in r}); ix={q:i for i,q in enumerate(N)}; P=2147483629
    M=[[0]*len(N) for _ in R]
    for i,r in enumerate(R):
        for q,c in r.items(): M[i][ix[q]]=c%P
    k=0
    for c in range(len(N)):
        p=next((i for i in range(k,len(M)) if M[i][c]),None)
        if p is None: continue
        M[k],M[p]=M[p],M[k]; iv=pow(M[k][c],P-2,P)
        for i in range(k+1,len(M)):
            if M[i][c]:
                f=M[i][c]*iv%P; M[i]=[(u-f*v)%P for u,v in zip(M[i],M[k])]
        k+=1
    return k
def C(x,o,at,sh):                                       # 列 x、一番近い 6 点の一番上を o とした値（at=高さ）
    return {(sh[0]+x,sh[1]+o-5+k):c for k,c in enumerate(lag(at-o+5))}
def Rw(y,o,at,sh): return {(sh[0]+o-5+k,sh[1]+y):c for k,c in enumerate(lag(at-o+5))}
def comb(*T):
    r={}
    for c,d in T:
        for q,v in d.items(): add(r,q,c*v)
    return r
def gs(a,b,t):                                          # D 8001025707 の g1〜g3
    s=(t*b,-t*a); top=lambda x:max(y for y in range(-40,40) if a*x+b*y<0); rt=lambda y:max(x for x in range(-60,60) if a*x+b*y<0)
    c=lambda x,at:C(x,top(x),at,s); r=lambda y,at:Rw(y,rt(y),at,s)
    G=[comb((1,c(1,0)),(-1,r(0,1)))]
    G.append(comb((1,c(0,0)),(-1,r(0,0))) if b>=2*a else comb((1,r(1,0)),(-1,c(0,1)),(-6,r(0,0)),(6,c(0,0))))
    if b<=2*a: G.append(comb((1,c(2,0)),(-1,r(0,2))))
    return G
def own(R):                                             # 自分だけの節点を持つ式の一番大きい組（総当たり、同じ式は 1 本）
    U=[]; 
    for r in R:
        k=tuple(sorted(r.items())); k2=tuple((q,-c) for q,c in k)
        if k not in U and k2 not in U: U.append(k)
    sup=[frozenset(q for q,_ in u) for u in U]; best=0
    for m in range(len(U),0,-1):
        for c in itertools.combinations(range(len(U)),m):
            if all(sup[i]-frozenset().union(*[sup[j] for j in c if j!=i]) for i in c): return m
    return 0
def sig(R):
    N=sorted({q for r in R for q in r}); ix={q:i for i,q in enumerate(N)}; M=np.zeros((len(R),len(N)))
    for i,r in enumerate(R):
        n=math.sqrt(sum(c*c for c in r.values()))
        for q,c in r.items(): M[i,ix[q]]=c/n
    return np.linalg.svd(M,compute_uv=False)[-1]
if __name__=='__main__':
    print('1. 余分な式は g の結合か、角ごとの本数、自分だけの節点（字どおり／2 点の組）',flush=True)
    for b in range(2,8):
        for a in range(1,b):
            if math.gcd(a,b)>1: continue
            T=list(range(-1,2)); J=outs(a,b,T); near=range(-12,13); G=[g for t in near for g in gs(a,b,t)]; bad=0; n=0; forms=set(); base=set()
            g0=[r for t in near for r in gs(a,b,t)]; keyG={tuple(sorted(r.items())) for r in g0}
            allr=[]
            for m in range(1,4):
                for s in itertools.combinations(T,m):
                    S={(t*b,-t*a) for t in s}
                    for r in eqs(a,b,base,S,J):
                        n+=1; allr.append(r)
            uniq=[dict(k) for k in {tuple(sorted(r.items())) for r in allr}]
            loc=[g for t in range(-3,4) for g in gs(a,b,t)]; rg=rank(loc); inside=rank(loc+uniq)==rg
            # 列ごとの私有の節点：長い列の g 全部で
            L=[(t,i,g) for t in range(-10,11) for i,g in enumerate(gs(a,b,t))]; cnt={}
            for t,i,g in L:
                for q in g: cnt[q]=cnt.get(q,0)+1
            mid=[(i,[abs(g[q]) for q in g if cnt[q]==1]) for t,i,g in L if t==0]; lit=all(v for _,v in mid)
            pair=''
            if not lit:
                g3=gs(a,b,0); oth={q for t,i,g in L if t for q in g}; cols=sorted({q for g in g3 for q in g}-oth); dets=set()
                for c in itertools.combinations(cols,3):
                    M=[[g.get(q,0) for q in c] for g in g3]; D=round(np.linalg.det(np.array(M,float))); 
                    if abs(D)==1: pair='3 点で行列式 ±1：%s'%(c,); break
            print((a,b),'g',len(g3 if not lit else gs(a,b,0)),'式',len(uniq),'g の張る空間の内',inside,'| 字どおり',lit,[max(v) if v else 0 for _,v in mid],pair,'| σ 長さ 5,20,40,80:',*['%.4f'%sig([g for t in range(k) for g in gs(a,b,t)]) for k in (5,20,40,80)],flush=True)
    print('2. D1 の基（配置 n の表）、角 2 つ、続く表 4 つまで',flush=True)
    for a,b in ((1,2),(1,3),(2,3)):
        J=outs(a,b,(0,1)); P=[(0,0),(b,-a)]; sets=[frozenset(s) for m in range(3) for s in itertools.combinations(P,m)]; res={}
        for base in sets:
            E={S:eqs(a,b,base,S,J) for S in sets}
            for m in range(1,4):
                for ts in itertools.combinations([s for s in sets if s!=base],m):
                    R=[r for S in ts for r in E[S]]; U=list({min(tuple(sorted(r.items())),tuple(sorted((q,-c) for q,c in r.items()))) for r in R}); R=[dict(u) for u in U]
                    if not R: continue
                    res[(len(base),m,tuple(sorted(tuple(sorted(s)) for s in ts)),tuple(sorted(base)))]=(rank(R),own(R) if len(R)<=16 else -1,len(R))
        print((a,b),'階数の最大',max(v[0] for v in res.values()),'組が足りない例',sorted({(v[0],v[1]) for v in res.values() if 0<=v[1]<v[0]}),'数えられない',sum(v[1]<0 for v in res.values()),'/',len(res),flush=True)
        for k,v in res.items():
            if 0<=v[1]<v[0]: print('   基の中の角',k[3],'ほかの表',k[2],'階数・組・行',v)
