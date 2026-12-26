import numpy as np
from math import factorial
from qrows import *
# --- 行の型：45 度の両側・全部の Q,P で、行が読む節点の t = 線からの段（相の側が正）
for e in((1,1),(-1,-1),(1,-1),(-1,1)):
    d=Dir(e); D=d.deps(); p,q=e; ts=set(); lev=set()
    W=range(min(D)-1,max(D)+2); W=list(W)
    for m in range(1<<len(W)):
        Q=frozenset(W[i] for i in range(len(W)) if m>>i&1)
        for j in d.js:
            for r in d.rows(j,Q):
                ts|={-q*a+p*b for a,b in r}
            if d.tie(j,Q) is not None: lev|={-q*a+p*b for a,b in d.red(j,Q)}
    al=[len(d.rows(j,frozenset())) for j in d.js]
    print(e,'札',D,'行の読む段',min(ts),max(ts),'結びの読む段（遠い節点も含む）',min(lev),max(lev))
def bspl(x,n):  # 中心の B スプライン（次数 n）
    from math import comb as C
    s=np.zeros_like(x)
    for k in range(n+2): s+=(-1)**k*C(n+1,k)*np.maximum(x+(n+1)/2-k,0)**n
    return s/factorial(n)
def ph(x): return bspl(x,5)+(bspl(x+1,3)-2*bspl(x,3)+bspl(x-1,3))/60
def dph(x): 
    B4=lambda y:bspl(y,4); B2=lambda y:bspl(y,2)
    g=lambda y:B4(y)+(B2(y+1)-2*B2(y)+B2(y-1))/60
    return g(x+.5)-g(x-.5)
print('節点の値',ph(np.array([0.,1,2,3])),dph(np.array([0.,1,2,3])))
gx,gw=np.polynomial.legendre.leggauss(12)
X=np.concatenate([k+.5+.5*gx for k in range(-3,3)]); Wt=np.concatenate([.5*gw]*6)  # x の座標、節点 a=0
S2=np.sqrt(2)
def K(t,w):    # 節点 (0,t)、線 (x,x)、弧長 s=√2 x。値と、h×法線の微分（相の向き (-1,1)/√2）
    E=np.exp(-2j*np.pi*w*S2*X)*Wt*S2
    a=ph(X)*ph(X-t); b=(-dph(X)*ph(X-t)+ph(X)*dph(X-t))/S2
    return np.array([(a*E).sum(),(b*E).sum()])
def low(w,T): 
    M=np.array([K(t,w) for t in T]); return np.linalg.svd(M,compute_uv=False)[-1]/S2**.5
ws=np.linspace(0,1/(2*S2),801)
b3=np.array([low(w,(3,4,5)) for w in ws])
for O in(.2132,.25,.3,.3535): print('段3,4,5 だけ：|w|<=%.4f の下限 %.3e'%(O,b3[ws<=O].min()))
A3=max(np.linalg.svd(np.array([K(t,w) for t in(3,4,5)]),compute_uv=False)[0] for w in ws)/S2**.5
print('A3 の上',A3)
# D の関数の高い周波数の分
def eta(r,O,n):   # n=5: φ̃, n=4: g
    th=np.linspace(-.5,.5,401); k=np.arange(-40,41)
    w=th[:,None]+k[None]
    sy=lambda z: np.sinc(z)**(n+1)*(1-(2*np.sin(np.pi*z))**2/60)
    v=sy(w)**2; hi=np.abs(w)/r>O
    return np.sqrt((v*hi).sum(1).max() and ((v*hi).sum(1)/v.sum(1)).max())
for O in(.2132,.25,.3,.3535): print(O,[ '%.2e'%eta(r,O,n) for r in(2.346,2.6,3.066) for n in(4,5)])
