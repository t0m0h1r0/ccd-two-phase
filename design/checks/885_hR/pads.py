from two import *
from collections import Counter
C=Counter(); big=[]
for p in range(-9,10):
    for q in range(-9,10):
        if gcd(p,q)!=1: continue
        e=(p,q); base,ext,pad=cells(e,30); f=lambda x,y:-q*x+p*y
        real=set(c for c in pad if max(f(c[0]+a,c[1]+b) for a in(0,1) for b in(0,1))>0) | {(x-a,y-b) for c in ext.values() for (x,y) in c for a in(0,1) for b in(0,1)}
        N=nodes(real); o,_=types(e,30); k=len({tuple(sorted(t[4].items())) for t in o if t[1] in N}); C[k]+=1
        if k>3: big.append((e,k))
print(C,big)
