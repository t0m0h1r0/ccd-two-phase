import sys,os
sys.path.insert(0,__file__.rsplit("/",2)[0]+"/q1")
from m1 import *
for mesh in("uni","nonuni"):
  for N in(48,96):
    r=np.ones(3) if mesh=="uni" else np.array([1,1.5,.7]);wd=np.tile(r,N//3)
    s=Sp(N,np.concatenate([[0],np.cumsum(wd/wd.sum())[:-1]]),10);M=s.space([3]*N);PM=M@M.T;Q=np.eye(s.nd)-PM;ops=[]
    J=range(3,34)
    for j in J:
        sm=[3]*N;sm[j]=2;Z=s.space(sm);ops.append(Q@Z@Z.T)
    o=[]
    for st in(0,1,2,5):
        # 始めの節点の型 3 通りの最大
        v=[]
        for a in range(3):
            X=np.eye(s.nd)
            for k in range(6): X=ops[a+st*k]@X
            v.append(np.linalg.norm(X,2)**.2)
        o.append(max(v))
    print(mesh,N,"theta s=0,1,2,5:",*[f"{x:.6f}" for x in o],"道具", "OK" if abs(o[0]-1)<1e-10 else "NG",flush=True)
