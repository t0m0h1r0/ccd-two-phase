import sys
from tie import *
def types(e,R=None,verbose=0):
    p,q=e
    R=R or 26
    base,ext,pad=cells(e,R)
    I=nodes(base); Pn=nodes(pad)
    red={}
    def reduce(n):      # 全部外の表で縮める
        if n in I: return {n:1}
        if n not in red:
            b=best(n,I); red[n]=comb(n,b[1])
        return red[n]
    owner={}            # 節点→それを中にする足しのセル
    for c in ext:
        for n in nodes([c]): owner.setdefault(n,set()).add(c)
    # 代表の j：線に沿う 1 周期
    out=[]
    L=p*p+q*q
    for j in Pn:
        if j in I: continue
        s=p*j[0]+q*j[1]
        if not(-L<2*s<=L): continue
        if max(map(abs,j))>9+L or max(map(abs,j))>24: continue
        d=-q*j[0]+p*j[1]
        kb=best(j,I)
        if kb is None: raise SystemExit('no base')
        S=I|nodes([c for c in ext if c not in owner.get(j,())])   # j を外に残す最大の表
        for k,(a,b) in OFF:
            if k>=kb[0]: break
            l=(j[0]+a,j[1]+b)
            if not inside(l,S): continue
            # 使う足しの節点
            r=dict(reduce(j)); 
            for n,v in comb(j,l).items(): add(r,reduce(n),-v)
            if r: out.append((d,j,k,l,r))
    return out,I
if __name__=='__main__':
    P=int(sys.argv[1])
    ds=[(p,q) for p in range(-P,P+1) for q in range(-P,P+1) if gcd(p,q)==1]
    for e in ds:
        o,I=types(e)
        uniq={}
        for t in o: 
            m=t[4]; g=max(abs(v) for v in m.values()); key=tuple(sorted(m.items())); 
            uniq.setdefault(key,t)
        print(e,len(o),len(uniq),[ (t[0],t[1],t[2][:2]) for t in uniq.values()][:6])
