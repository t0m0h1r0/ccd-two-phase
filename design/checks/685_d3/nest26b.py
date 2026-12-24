import itertools, numpy as np
from nest26 import *
a,b=1,2; A=gs(a,b,0)[1]; B=gs(a,b,-1)[2]; own2={0:[1],-1:[2]}
oth={q for t in range(-12,13) for i,x in enumerate(gs(a,b,t)) if i+0 not in own2.get(t,[]) for q in x}
free=sorted((set(A)|set(B))-oth); print('組 {角 t の g2, 隣の角 t-1 の g3} だけの節点',free,[(A.get(q,0),B.get(q,0)) for q in free])
for c in itertools.combinations(free,2):
    M=np.array([[x.get(q,0) for q in c] for x in (A,B)],float); print(c,'行列式 %.0f'%np.linalg.det(M),'逆の大きさ %.2f'%np.linalg.norm(np.linalg.inv(M),2))
M=np.array([[x.get(q,0) for q in free] for x in (A,B)],float); print('全部の節点で直す時の逆の大きさ %.3f'%(1/np.linalg.svd(M,compute_uv=False)[-1]))
print('対照 sigma（同じ式 2 本）%.1e'%sig([A,A]))
J=outs(a,b,(0,1)); P=[(0,0),(b,-a)]; R=[r for S in ({P[0]},{P[1]},set(P)) for r in eqs(a,b,set(),S,J)]; print('基 T_外：階数',rank(R),'2 つの角の g を足しても',rank(R+gs(a,b,0)+gs(a,b,1)))
