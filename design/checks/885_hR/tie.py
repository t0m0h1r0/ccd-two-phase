# 自分の台本：1 本の線の上の角の札を全部の型で動かした時の「余分な式」（整数・分数だけ）
from math import gcd
from functools import lru_cache
LAM=(1,63,321,1023,2561,5503)
@lru_cache(None)
def lag(j,l):          # 節点 l..l+5 から j への 5 次 Lagrange
    from fractions import Fraction as F
    r=[]
    for a in range(l,l+6):
        v=F(1)
        for b in range(l,l+6):
            if b!=a: v*=F(j-b,a-b)
        assert v.denominator==1; r.append(int(v))
    return tuple(r)
def cells(e,R):        # 相＝ n·x>0, n=(-q,p)。満ちたセル（角の外は線の上も外）と、線の角ごとの足しのセル
    p,q=e; f=lambda x,y:-q*x+p*y
    base=set(); ext={}; pad=set()
    for x in range(-R,R):
        for y in range(-R,R):
            c=[(x,y),(x+1,y),(x,y+1),(x+1,y+1)]; s=[f(*t) for t in c]
            if min(s)>0: base.add((x,y))
            elif min(s)==0: ext[(x,y)]=tuple(t for t,u in zip(c,s) if u==0)
            if max(s)>0:
                for a in(-1,0,1):
                    for b in(-1,0,1): pad.add((x+a,y+b))
    return base,ext,pad
def nodes(cs):
    o=set()
    for x,y in cs:
        for a in range(-2,4):
            for b in range(-2,4): o.add((x+a,y+b))
    return o
def keyB(j,l):
    d=[max(l[k]-j[k],0,j[k]-l[k]-5) for k in(0,1)]
    if max(d)>5: return None
    return (LAM[d[0]]*LAM[d[1]],d[0]+d[1],l[0]-j[0],l[1]-j[1])
OFF=sorted((keyB((0,0),(a,b)),(a,b)) for a in range(-10,6) for b in range(-10,6) if keyB((0,0),(a,b)))
def inside(l,S): return all((l[0]+a,l[1]+b) in S for a in range(6) for b in range(6))
def best(j,S):
    for k,(a,b) in OFF:
        l=(j[0]+a,j[1]+b)
        if inside(l,S): return k,l
def comb(j,l):
    X=lag(j[0],l[0]);Y=lag(j[1],l[1])
    return {(l[0]+a,l[1]+b):X[a]*Y[b] for a in range(6) for b in range(6) if X[a]*Y[b]}
def add(d,e,c):
    for k,v in e.items():
        w=d.get(k,0)+c*v
        if w: d[k]=w
        else: d.pop(k,None)
