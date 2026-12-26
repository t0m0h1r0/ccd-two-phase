from two import *
import sys
def fare(n):
    a,b,c,d=0,1,1,n; F=[(0,1)]
    while c<=n:
        k=(n+b)//d; a,b,c,d=c,d,k*c-a,k*d-b; F.append((a,b))
        if (a,b)==(1,1): break
    return F
n=int(sys.argv[1]); F=fare(n)
sl=[(d,c) for c,d in F]+[(F[i][1]+F[i+1][1],F[i][0]+F[i+1][0]) for i in range(len(F)-1)]
full=set()
for p,q in sl:
    for a,b in((p,q),(q,p)):
        for s in(1,-1):
            for t in(1,-1): full.add((a*s,b*t))
full=sorted(full); part=int(sys.argv[2]);of=int(sys.argv[3])
rows={};mx=0;dm=0
for i,e in enumerate(full):
    if i%of!=part: continue
    # 1 周期の j のうち角の近くだけ：types は角 0 の近くの j を s∈[0,L) で取るので、角の両側を見るため範囲を絞る
    p,q=e;R=34
    o,I=types(e,R)
    k=len({tuple(sorted(t[4].items())) for t in o}); rows[e]=k
    dm=max([dm]+[t[2][1] for t in o])
import json; json.dump([[list(k),v] for k,v in rows.items()],open('far%d.json'%part,'w'))
print(len(rows),dm)
