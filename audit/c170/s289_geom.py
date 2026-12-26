import sys,io,contextlib
from fractions import Fraction as F
import mpmath as mp
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
E.N=64
P0={c:[F(v) for v in E.phi_cell(0,c%64)] for c in range(-3,3)}   # φ̃(s) = Σ P0[c][k] (s-c)^k for s in [c,c+1]
mp.mp.dps=60
def phi(s):
    c=int(mp.floor(s));
    if c not in P0: return mp.mpf(0)
    t=s-c;return sum(mp.mpf(a.numerator)/a.denominator*t**k for k,a in enumerate(P0[c]))
def dphi(s):
    c=int(mp.floor(s))
    if c not in P0: return mp.mpf(0)
    t=s-c;return sum(k*mp.mpf(a.numerator)/a.denominator*t**(k-1) for k,a in enumerate(P0[c]) if k>0)
if __name__=="__main__":
    print("Σφ̃(k)=",sum(phi(mp.mpf(k)) for k in range(-3,3)), "範囲",[ (c,len(P0[c])) for c in P0])
    for Nc in (8,16):
        th=2*mp.pi/Nc; ph=sum(phi(mp.mpf(k))*mp.cos(k*th) for k in range(-3,4))
        R0=12; rc=R0/ph
        def X(sg):
            x=y=mp.mpf(0)
            for j in range(Nc):
                for sh in (-1,0,1):
                    s=sg-j-sh*Nc
                    if -3<=s<3:
                        w=phi(s);x+=rc*mp.cos(j*th)*w;y+=rc*mp.sin(j*th)*w
            return x,y
        x0,y0=X(mp.mpf(0));xq,yq=X(mp.mpf(Nc)/4)
        print("Nc",Nc,"φ̂",mp.nstr(ph,20),"X(0)=",mp.nstr(x0,25),"y",mp.nstr(y0,10),"→ x(0)−12 =",mp.nstr(x0-12,5))
        # 半径の振れ（節点の間）
        rs=[mp.hypot(*X(mp.mpf(i)/8)) for i in range(0,Nc*8)]
        print("   半径/R0−1：最大",mp.nstr(max(rs)/12-1,5),"最小",mp.nstr(min(rs)/12-1,5),"最大 x:",mp.nstr(max(X(mp.mpf(i)/64)[0] for i in range(-64,65))-12,5))
