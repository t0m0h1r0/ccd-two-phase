from t import *
import sys
rng=np.random.default_rng(int(sys.argv[1]))
def wt(ph,c):
    cx,cy=ph.c;i,k=c
    d=ph.r-np.hypot(max(abs(i-cx),abs(i+1-cx)),max(abs(k-cy),abs(k+1-cy))) if ph.inn else np.hypot(max(i-cx,cx-i-1,0),max(k-cy,cy-k-1,0))-ph.r
    return min(1.,max(0.,2*d))
def conn(P):
    if not P: return False
    S=set(P); st=[S.pop()]
    while st:
        a,b=st.pop()
        for q in ((a+1,b),(a-1,b),(a,b+1),(a,b-1)):
            if q in S: S.remove(q); st.append(q)
    return not S
def off(s,j):
    return {j} if s.inner(j) else {q for q,_ in s.tie(j)}
for inn,rs in ((True,(3.0,3.3,3.34,3.6,4.,6.,12.)),(False,(3.34,3.7,4.,4.25,4.5,4.75,5.,5.25,5.5,6.,6.5,7.,8.,12.))):
    for r in rs:
        bad=np.zeros((2,4),int);tot=0
        cs=[tuple(rng.random(2)) for _ in range(20 if r<8 else 8)]+[(0.,0.),(.5,.5),(.5,0.)]+[(cx,np.ceil(r)+e-r) for cx in (0.,.5) for e in (.001,.3)]
        for c in cs:
            ph=Ph(c,r,inn); s=Sp(ph); W={}
            for K in cuts(ph):
                i,k=K; rd=set()
                for a in range(6):
                    for b in range(6): rd|=off(s,(i+a-2,k+b-2))
                P={(j[0]+a,j[1]+b) for j in rd for a in range(-3,3) for b in range(-3,3) if s.full(j[0]+a,j[1]+b)}
                for q in P:
                    if q not in W: W[q]=wt(ph,q)
                tot+=1
                for m,Q in enumerate((P,{q for q in P if max(abs(q[0]-i),abs(q[1]-k))<=5})):
                    for l,w0 in enumerate((1e-12,.5,1.)): bad[m,l]+=not conn([q for q in Q if W[q]>=w0])
                    o={q for q in Q if W[q]>=1}; bad[m,3]+=not any(all((a+p,b+q) in o for p in range(3) for q in range(3)) for a,b in o)
        print('in ' if inn else 'out',r,'K',tot,'A unconn w>0,.5,1 / no3x3',bad[0],' B',bad[1],flush=True)
