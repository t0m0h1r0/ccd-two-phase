# 45°の境の式の行だけの最小の特異値 g_S。相 x+y<0。境 t：n_{t-1} 外・n_t 中（n_t=(t,-t)）。未知は内の節点(σ<0)
import numpy as np, itertools
from math import comb
def ex(d): # 最も近い 6 点(距離 d,d+1,..)から d 先の 5 次外挿の係数
    x=-np.arange(6)-0.; return [np.prod([(d-x[k])/(x[j]-x[k]) for k in range(6) if k!=j]) for j in range(6)]
def add(r,k,v): r[k]=r.get(k,0)+v
def R(r,x,y,s): # 行 y の内(σ<0)の一番近い 6 点から (x,y) の値
    x0=-y-1
    for j,w in enumerate(ex(x-x0)): add(r,(x0-j,y),s*w)
def C(r,x,y0,d,s): # 列 x、一番上が線上の角 (x,y0)（その値は行の延長）で d 上
    for j,w in enumerate(ex(d)):
        if j==0: R(r,x,y0,s*w)
        else: add(r,(x,y0-j),s*w)
def rows(t):
    a={}; C(a,t,-t,1,1); R(a,t,1-t,-1); b={}; C(b,t+1,-t-1,2,1); R(b,t+1,1-t,-1); return a,b
def g(S):
    L=[r for t in S for r in rows(t)]; ks=sorted({k for r in L for k in r}); ix={k:i for i,k in enumerate(ks)}; M=np.zeros((len(L),len(ks)))
    for i,r in enumerate(L):
        for k,v in r.items(): M[i,ix[k]]=v
    M/=np.linalg.norm(M,axis=1)[:,None]; return np.linalg.svd(M,compute_uv=0)[-1]
# 道具の行：5 次式で残り 0（丸めの大きさ）、G の値 1:0.7846 2:0.0835 3:0.0455 4:0.0256 6:0.0102 8:0.0051 9:0.0039 15:0.0012
p=lambda x,y:(x-.3)**2*(y+.2)**3+x**5-y**4
print('5次式の残り',max(abs(sum(v*p(*k) for k,v in r.items()))/sum(abs(v*p(*k)) for k,v in r.items()) for t in range(3) for r in rows(t)))
for m in (1,2,3,4,6,8,9,10,12,15): print(m,'続く境 g=%.5f'%g(range(m)),'全体>= %.5f'%(.354*min(.339,g(range(m)))))
rng=np.random.default_rng(0); print('10 本、間 1〜7 乱数 4000 組の最小 %.5f'%min(g(np.cumsum(rng.choice(8,10,p=[0,.65]+[.35/6]*6))) for _ in range(4000)), '間 1 つだけ 2〜7 の最小 %.5f'%min(g(np.cumsum([0]+[1]*i+[d]+[1]*(8-i))) for i in range(9) for d in range(2,8)))
