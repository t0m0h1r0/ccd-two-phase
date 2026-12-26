from exact import *
import sys
# 線の角の番号 i の足しのセル c_i。Q（在りの集合、整数の印）を底にして、P⊇Q の結びの差の行
class Dir:
    def __init__(s,e,R=34):
        s.e=e;p,q=e;L=p*p+q*q
        s.base,ext,pad,s.I,s.Pn=setup(e,R)
        s.idx={}
        for c,cor in ext.items():
            assert len(cor)==1; s.idx[(p*cor[0][0]+q*cor[0][1])//L]=c
        s.N={i:nodes([c]) for i,c in s.idx.items()}
        s.js=[j for j in s.Pn if j not in s.I and -L<2*(p*j[0]+q*j[1])<=L and max(map(abs,j))<=24]
        s.info={}
        s.memo={}
    def jinfo(s,j):
        if j not in s.info:
            kb=best(j,s.I); cand=[i for i in s.N if j not in s.N[i]]
            S=s.I.union(*[s.N[i] for i in cand]); bl=[]
            for k,(a,b) in OFF:
                if k>=kb[0]: break
                l=(j[0]+a,j[1]+b)
                if inside(l,S):
                    B=[(l[0]+x,l[1]+y) for x in range(6) for y in range(6)]
                    nd=[frozenset(i for i in cand if n in s.N[i]) for n in B if n not in s.I]
                    bl.append((l,nd))
            own=frozenset(i for i in s.N if j in s.N[i])
            rel=frozenset().union(*[x for _,nd in bl for x in nd]) if bl else frozenset()
            s.info[j]=(kb[1],bl,own,rel)
        return s.info[j]
    def sh(s,j,k): return (j[0]+k*s.e[0],j[1]+k*s.e[1])
    def tie(s,j,Q):     # j の結びのブロック（中なら None）
        kb,bl,own,rel=s.jinfo(j)
        if own&Q: return None
        for l,nd in bl:
            if all(x&Q for x in nd): return l
        return kb
    def red(s,j,Q):
        if j in s.I: return {j:1}
        kb,bl,own,rel=s.jinfo(j)
        key=(j,frozenset(Q&(own|rel))) 
        l=s.tie(j,Q)
        if l is None: return {j:1}
        r={}
        for n,v in comb(j,l).items(): add(r,s.red(n,Q),v)
        return r
    def rows(s,j,Q):    # P は Q を含む全部：使うブロックの集まり
        kb,bl,own,rel=s.jinfo(j)
        if own&Q: return []
        free=sorted(rel-Q-own); ls=set()
        for m in range(1<<len(free)):
            P=Q|{free[i] for i in range(len(free)) if m>>i&1}
            ls.add(s.tie(j,P))
        b=s.red(j,Q); out=[]
        for l in ls:
            r=dict(b)
            for n,v in comb(j,l).items(): add(r,s.red(n,Q),-v)
            if r: out.append(r)
        return out
    def deps(s):        # 角 0 の組の行が見る札の番号
        D=set()
        def go(j):
            if j in s.I: return
            kb,bl,own,rel=s.jinfo(j)
            new=(own|rel)
            if j in seen: return
            seen.add(j); D.update(new)
            for l in [kb]+[l for l,_ in bl]:
                for n in comb(j,l): go(n)
        seen=set()
        for j in s.js: go(j)
        return sorted(D)
if __name__=='__main__':
    for a in sys.argv[1:]:
        e=tuple(map(int,a.split(','))); d=Dir(e); D=d.deps()
        allr={}
        for m in range(1<<len(D)):
            Q=frozenset(D[i] for i in range(len(D)) if m>>i&1)
            for j in d.js:
                for r in d.rows(j,Q): allr.setdefault(tuple(sorted(r.items())),(j,sorted(Q)))
        print(e,'札の番号',D,'行の型',len(allr))
        sup=set(n for r in allr for n,_ in r)
        oth=set()
        for i in range(-30,31):
            if i: oth|={d.sh(n,i) for n in sup}
        own=sorted(sup-oth)
        bad=0;ratio=0
        for m in range(1<<len(D)):
            Q=frozenset(D[i] for i in range(len(D)) if m>>i&1)
            rs=[r for j in d.js for r in d.rows(j,Q)]
            if not rs: continue
            al=sorted(set(n for r in rs for n in r))
            M=np.array([[r.get(n,0) for n in al] for r in rs],float); Mo=np.array([[r.get(n,0) for n in own] for r in rs],float) if own else np.zeros((len(rs),1))
            rk=np.linalg.matrix_rank(M)
            if np.linalg.matrix_rank(Mo)<rk: bad+=1
            else: ratio=max(ratio,np.linalg.norm(np.linalg.pinv(Mo)@M,2))
        print('   自分だけの節点',own,'階数の足りない札',bad,'/',1<<len(D),'直しの大きさ',round(ratio,2))
