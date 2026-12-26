from qrows import *
import sys
# (1) 45 度：列が一様な所（Q も P も一様）で行が 0 か、行が替わり目からどこまで
for e in((1,1),(-1,-1),(1,-1),(-1,1)):
    d=Dir(e); al=frozenset(range(-9,10)); m=0
    for j in d.js:
        for Q in(frozenset(),):
            b=d.red(j,Q); l=d.tie(j,al)
            if l is None: continue
            r=dict(b)
            for n,v in comb(j,l).items(): add(r,d.red(n,Q),-v)
            if r: m+=1
    # 替わり目 1 つ（番号 c 以下だけ中 / 以上だけ中 / 1 つだけ中・外）: 行の在る角の番号
    far=0
    for pat in('le','ge','one','hole'):
        for c in range(-8,9):
            P={'le':frozenset(range(-12,c+1)),'ge':frozenset(range(c,13)),'one':frozenset([c]),'hole':frozenset(range(-12,13))-{c}}[pat]
            for j in d.js:
                l=d.tie(j,P)
                if l is None: continue
                r=dict(d.red(j,frozenset()))
                for n,v in comb(j,l).items(): add(r,d.red(n,frozenset()),-v)
                if r: far=max(far,abs(c))
    print(e,'一様な列で 0 でない行',m,'替わり目からの番号の距離の最大',far)
# (2) 行の広がり

n=14; mx=0;bad=0
F=[(0,1)];a,b,c,dd=0,1,1,n
while c<=n:
    k=(n+b)//dd; a,b,c,dd=c,dd,k*c-a,k*dd-b; F.append((a,b))
    if (a,b)==(1,1): break
import itertools
D=[(F[i][1]+F[i+1][1],F[i][0]+F[i+1][0]) for i in range(len(F)-1)]+[(y,x) for x,y in F if y>8]
for i,(p,q) in enumerate(D):
    for a,b in((p,q),(q,p)):
        for s in(1,-1):
            for t in(1,-1):
                o,I=types((a*s,b*t),30)
                for x in o: 
                    N=list(x[4])+[x[1]]+[(x[3][0]+u,x[3][1]+v) for u in(0,5) for v in(0,5)]
                    mx=max(mx,max(max(map(abs,z)) for z in N))
print('行と使うブロックの、角からの最大の距離',mx)
