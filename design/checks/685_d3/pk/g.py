# P_K（読む節点に触れる旧い満ちたセル）：辺でつながるか、K からの距離、3x3 を含むか、重なり N。 見込み：r>=2.84 で全部つながる・3x3 を含む、距離<=13、N<=300
from t import *
rng=np.random.default_rng(11)
for inn in (True,False):
    for r in (1.42,2.0,2.84,4.,8.,20.):
        nc=n3=tot=0;dm=0;ov=0;sz=0
        cs=[tuple(rng.random(2)) for _ in range(12 if r<8 else 5)]
        for cx in (.5,0.):
            for m in (1,2):
                for sg in (1e-3,-1e-3): cs.append((cx,np.ceil(r)+r-(r*r-m*m/4)**.5+sg-r))
        for c in cs:
            ph=Ph(c,r,inn); s=Sp(ph); cnt={}
            for K in cuts(ph):
                i,k=K; rd=set()
                for a in range(6):
                    for b in range(6):
                        j=(i+a-2,k+b-2); rd|={j} if s.inner(j) else {q for q,_ in s.tie(j)}
                P={(j[0]+a,j[1]+b) for j in rd for a in range(-3,3) for b in range(-3,3) if s.full(j[0]+a,j[1]+b)}
                for c_ in P: cnt[c_]=cnt.get(c_,0)+1
                tot+=1; dm=max(dm,max(max(abs(a-i),abs(b-k)) for a,b in P)); sz=max(sz,len(P))
                st=[next(iter(P))]; seen=set(st)
                while st:
                    a,b=st.pop()
                    for q in ((a+1,b),(a-1,b),(a,b+1),(a,b-1)):
                        if q in P and q not in seen: seen.add(q); st.append(q)
                nc+=len(seen)<len(P); n3+=not any(all((a+p,b+q) in P for p in range(3) for q in range(3)) for a,b in P)
            ov=max(ov,max(cnt.values()))
        print(inn,r,'K',tot,'unconnected',nc,'no3x3',n3,'dist',dm,'cells',sz,'overlap(cut K)',ov,flush=True)
