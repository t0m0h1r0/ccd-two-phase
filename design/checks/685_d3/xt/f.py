import sys; sys.path.insert(0,'../pk'); import numpy as np
from t import Ph,Sp
def cnt(ph,r):
    s=Sp(ph); R=int(r)+9; o={}
    for kind in ('in','full'):
        n=[0,0,0]
        for a in range(-R,R+1):
            for b in range(-R,R+1):
                for da,db in ((0,0),(0,1),(1,0),(1,1)):
                    if a+da>R or b+db>R: continue
                    if kind=='in': ok=all(s.inner((a+p,b+q)) for p in range(da+1) for q in range(db+1))
                    else: ok=any(s.full(a+i,b+j) for i in range(da-3,3) for j in range(db-3,3))
                    n[da+db]+=ok
        o[kind]=(n,n[0]-n[1]+n[2])
    return o
print('example',cnt(Ph((21-(400-4.5**2/4)**.5+0*0-1,.5),20.,False),20.))
rng=np.random.default_rng(3); T=[]
for r in (6.,20.):
    for inn in (True,False):
        L=[]
        for _ in range(20 if r>10 else 60):
            c=cnt(Ph(tuple(rng.random(2)),r,inn),r); L.append((c['in'][1],c['full'][1],c['in'][0][1]-c['full'][0][1],c['in'][0][2]-c['full'][0][2]))
        print(r,inn,'(chi in, chi full, dedge, dface):',sorted(set(L)))
