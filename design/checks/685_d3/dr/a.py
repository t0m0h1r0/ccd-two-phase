import sys; sys.path.insert(0,'../pk')
from t import *
rng=np.random.default_rng(4)
def chi(N): # spanned complex of node set N: b0, euler
    N=set(N); E=sum((a+1,b) in N for a,b in N)+sum((a,b+1) in N for a,b in N); F=sum((a+1,b) in N and (a,b+1) in N and (a+1,b+1) in N for a,b in N)
    S=set(N); c=0
    while S:
        c+=1; st=[S.pop()]
        while st:
            a,b=st.pop()
            for q in ((a+1,b),(a-1,b),(a,b+1),(a,b-1)):
                if q in S: S.remove(q); st.append(q)
    return c,len(N)-E+F
def run(ph):
    s=Sp(ph); R=int(ph.r)+12; rg=range(-R,R+1); act=set()
    for i in range(-R-3,R+4):
        for k in range(-R-3,R+4):
            if ph.meets(i,k): act|={(i+a-2,k+b-2) for a in range(6) for b in range(6)}
    if not ph.inn: act={j for j in act if max(abs(j[0]),abs(j[1]))<=R}
    img={}
    out=[j for j in act if not s.inner(j)]
    for j in out:
        t=s.tie(j)
        if t is None: return 'notie'
        xs=[q[0] for q,_ in t]; ys=[q[1] for q,_ in t]; img[j]=(min(xs),max(xs),min(ys),max(ys))
    g=lambda j: img.get(j,(j[0],j[0],j[1],j[1])); bad=[0,0,0]; seen={}
    def ok(js):
        q=[g(j) for j in js]; b=(min(x[0] for x in q),max(x[1] for x in q),min(x[2] for x in q),max(x[3] for x in q))
        if b not in seen: seen[b]=chi([(x,y) for x in range(b[0],b[1]+1) for y in range(b[2],b[3]+1) if s.inner((x,y))])==(1,1)
        return seen[b]
    for j in {(a+p,b+q) for a,b in out for p in (-1,0) for q in (-1,0)}|set(out):
        a,b=j
        if j in act and not s.inner(j): bad[0]+=not ok([j])
        for e in ([(a,b),(a+1,b)],[(a,b),(a,b+1)]):
            if all(x in act for x in e) and any(x in img for x in e): bad[1]+=not ok(e)
        f=[(a,b),(a+1,b),(a,b+1),(a+1,b+1)]
        if all(x in act for x in f) and any(x in img for x in f): bad[2]+=not ok(f)
    Kin=[j for j in act if s.inner(j)]
    return bad,chi(Kin)
for inn in (True,False):
    for r in (1.42,1.6,2.,2.5,2.84,3.2,3.54,4.,4.25,5.,6.,7.,8.,12.):
        nt=0;B=np.zeros(3,int);bc=0;gl={}
        cs=[tuple(rng.random(2)) for _ in range(12)]+[(0.,0.),(.5,.5),(.5,0.)]+[(cx,np.ceil(r)+e-r) for cx in (0.,.5) for e in (.001,.05)]
        for c in cs:
            z=run(Ph(c,r,inn))
            if z=='notie': nt+=1; continue
            B+=z[0]; bc+=any(z[0]); gl[z[1]]=gl.get(z[1],0)+1
        print(inn,r,'notie',nt,'bad node/edge/face',B,'bad cases',bc,'/',len(cs),'(b0,chi) K_in',gl,flush=True)
