from two import *
import sys, itertools, numpy as np
def setup(e,R=34):
    base,ext,pad=cells(e,R); return base,ext,pad,nodes(base),nodes(pad)
def exact(e,R=34,Qbase=False,lim=24):
    p,q=e;L=p*p+q*q
    base,ext,pad,I,Pn=setup(e,R)
    N={c:nodes([c]) for c in ext}
    out={}; kmax=0
    for j in Pn:
        if j in I: continue
        s=p*j[0]+q*j[1]
        if not(-L<2*s<=L) or max(map(abs,j))>lim: continue
        kb=best(j,I)
        cand=[c for c in ext if j not in N[c]]
        S=I.union(*[N[c] for c in cand]) if cand else I
        bl=[]
        for k,(a,b) in OFF:
            if k>=kb[0]: break
            l=(j[0]+a,j[1]+b)
            if inside(l,S): bl.append((k,l,{(l[0]+x,l[1]+y) for x in range(6) for y in range(6)}))
        if not bl: continue
        rel=[c for c in cand if any(N[c]&(B-I) for _,_,B in bl)]
        kmax=max(kmax,len(rel))
        tab={}
        need=[(l,[sum(1<<i for i,c in enumerate(rel) if n in N[c]) for n in B-I]) for _,l,B in bl]
        for m in range(1<<len(rel)):
            tab[m]=next((l for l,nd in need if all(m&w for w in nd)),kb[1])
        ms=set(tab.values())
        out[j]=(kb[1],ms,rel,tab)
    return out,I,kmax
if __name__=='__main__':
    for a in sys.argv[1:]:
        e=tuple(map(int,a.split(',')))
        o,I,km=exact(e)
        print(e,'kmax',km,{j:(v[0],[b for b in v[1] if b!=v[0]]) for j,v in o.items() if len(v[1])>1})
