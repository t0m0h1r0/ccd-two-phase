import sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from m1 import *
u0=lambda x:A(x)+Bf(x)
for mesh in("nonuni","uni"):
    r=np.array([1,1.5,.7]) if mesh=="nonuni" else np.ones(3)
    for row in"BF":
        v=[];f=[];Ns=(24,48,96,192)
        for N in Ns:
            wd=np.tile(r,N//3);b=np.concatenate([[0],np.cumsum(wd/wd.sum())[:-1]]);s=Sp(N,b,10)
            M=s.space([3]*N);sm=[2]*N if row=="B" else [3]*N
            if row=="F": sm[N//4]=2
            Z=s.space(sm)
            q=lambda g:np.linalg.norm((lambda y:y-M@(M.T@y))(Z@(Z.T@g)))
            v.append(q(s.load(u0)));f.append(q(s.load(lambda x:1+0*x)))
        print(mesh,row,"q0",*[f"{x:.3e}" for x in v],"傾き",*[f"{np.log2(v[i]/v[i+1]):.2f}" for i in range(3)],"床",*[f"{x:.0e}" for x in f],flush=True)
