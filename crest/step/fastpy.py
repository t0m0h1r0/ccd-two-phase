"""B の見積もり用の差し替え（正式な候補ではない）。数式は同じ：(1) t4.Op の節点だけに依る基底の表を Nc ごとに 1 回だけ作る。(2) gradA は表だけを使う。(3) theta.Curve.ev を、4 倍の FFT の格子＋近くの 16 点の核（非一様 FFT の 2 型）で評価する。"""
import sys, numpy as np
pass; pass
import t4, theta, curve
_pp=t4.pphi; TAB={}
def pphi(t,Nc,d=0):
    k=(t.tobytes(),Nc,d) if isinstance(t,np.ndarray) and t.size==2*Nc*t4.NG else None
    if k is None: return _pp(t,Nc,d)
    r=TAB.get(k)
    if r is None: r=TAB[k]=_pp(t,Nc,d); r.setflags(write=False)
    return r
t4.pphi=pphi
from numpy.polynomial.legendre import leggauss
W_=16; BETA=2.30*W_
def _ker(x): return np.exp(BETA*(np.sqrt(np.maximum(1-(2*x/W_)**2,0))-1))
_g,_w=leggauss(80); DEC={}; COEF=None; MID="new"  # "old": the middle mode n/2 is added as a constant, as theta.Curve.ev does (s.k[n/2]=0)
def _coef():
    """核を W_ 個の区間ごとに 17 次のチェビシェフの補間で持つ（exp・sqrt を点ごとに呼ばない）"""
    global COEF
    n=18; t=np.cos(np.pi*(np.arange(n)+.5)/n); V=np.polynomial.chebyshev.chebvander(t,n-1); COEF=np.stack([np.linalg.solve(V,_ker((t+1)/2+(a-W_//2))) for a in range(W_)],1); return COEF
def ev(s,p,d=0,F=None):
    F=s.F if F is None else F; n=s.n; key=(id(F),d); mem=s.__dict__.setdefault("_nu",{}); g=mem.get(key)
    if g is None or g[0] is not F:
        M=4*n
        if n not in DEC:
            k=np.fft.fftfreq(n,1/n); k[n//2]=0 if MID=="old" else k[n//2]; DEC[n]=(W_/2*(_w[None,:]*_ker(_g*W_/2)[None,:]*np.cos(2*np.pi*k[:,None]/M*_g[None,:]*W_/2)).sum(1),k.astype(int))
        ph,k=DEC[n]; c=np.abs(F)>1e-16*np.abs(F).max(); K=int(np.abs(s.k[c]).max()); q=np.where(np.abs(s.k)<=K,F*(1j*s.k)**d,0)/ph; G=np.zeros(M,complex); np.add.at(G,k%M,q); g=mem[key]=(F,np.fft.ifft(G)*M)
    G=g[1]; M=len(G); C=_coef() if COEF is None else COEF; x=np.asarray(p)*M/(2*np.pi); j=np.floor(x); f=x-j; o=np.zeros(len(x),complex); j=j.astype(np.int64)
    V=np.polynomial.chebyshev.chebvander(2*f-1,C.shape[0]-1)@C      # 節点 j+W/2-a までの距離 = f+a-W/2
    ix=(j[:,None]+(W_//2-np.arange(W_))[None,:])%M; return (V*G[ix]).sum(1)
theta.Curve.ev=ev
def gradA(c):
    Nc=len(c); sig,W=t4.nodes(Nc,t4.NG); zp=curve.evalz(c,sig,1); Xp=np.c_[zp.real,zp.imag]; Nv=np.c_[Xp[:,1],-Xp[:,0]]; k=("P",Nc)
    if k not in TAB: TAB[k]=np.stack([_pp(sig-m,Nc) for m in np.arange(Nc)],1)
    P=TAB[k]; g=np.zeros(2*Nc)
    for dd in range(2): g[dd::2]=(P*W[:,None]*Nv[:,dd:dd+1]).sum(0)
    return g
import r3g; r3g.RM.gradA=gradA
if __name__=="__main__":
    import runpy, os; sys.argv=["r3t.py"]; runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "r3t.py"),run_name="__main__")
