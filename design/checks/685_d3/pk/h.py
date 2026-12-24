# 外の相の複体の穴（D11 定理 3 の K_Ω・K_in）。見込み（紙）：K_Ω の穴＝5x5 セルが円の内：r<2.5√2=3.536 で必ず閉じ、r>=3√2=4.243 で必ず開く。K_in の穴＝節点の 36 セルが全部円に触れる：r<2√2=2.828 で必ず閉じ、r>=2.5√2=3.536 で必ず開く
import numpy as np
rng=np.random.default_rng(2)
def f(c,r):
    G=np.arange(-9,10); X,Y=np.meshgrid(G,G,indexing='ij')
    far=np.hypot(np.maximum(abs(X-c[0]),abs(X+1-c[0])),np.maximum(abs(Y-c[1]),abs(Y+1-c[1]))); near=np.hypot(np.maximum(np.maximum(X-c[0],c[0]-X-1),0),np.maximum(np.maximum(Y-c[1],c[1]-Y-1),0))
    inside=far<=r; full=near>=r
    a=any(inside[i:i+5,k:k+5].all() for i in range(15) for k in range(15)); b=any((~full[i:i+6,k:k+6]).all() for i in range(14) for k in range(14)); return a,b
for r in (2.7,2.82,2.84,3.0,3.5,3.53,3.55,4.0,4.2,4.23,4.25,5.):
    v=np.array([f(c,r) for c in [(0.,0.),(.5,.5),(0.,.5),(.499,.499),(.001,.001)]+[tuple(rng.random(2)) for _ in range(300)]]); print(r,'K_Omega open %.2f  K_in open %.2f'%tuple(v.mean(0)))
