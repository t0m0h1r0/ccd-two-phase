import mpmath as mp
from s289_geom import phi,dphi
mp.mp.dps=40
Nc=16;th=2*mp.pi/Nc;c=mp.quad(lambda s:phi(s)*mp.cos(th*s),[-3,-2,-1,0,1,2,3]);rc=12/c   # 連続 FT（A の T1 (a)）
C={j:(24+rc*mp.cos(j*th),24+rc*mp.sin(j*th)) for j in range(-3,4)}
X=lambda s,d=0:(sum(C[j][0]*(phi if d==0 else dphi)(s-j) for j in C),sum(C[j][1]*(phi if d==0 else dphi)(s-j) for j in C))
print("x_pole−36 =",mp.nstr(X(0)[0]-36,6),"（A：5.20638e-7）")
sb=mp.findroot(lambda s:X(s)[0]-36,7e-4);xs,ys=X(sb,1)
print("σ_b=",mp.nstr(sb,5),"（A の 2 交点の間 7.5e-4 ↔ 2σ_b=",mp.nstr(2*sb,4),"）  x′(σ_b)=",mp.nstr(xs,4),"  y′=",mp.nstr(ys,4))
for name,u in (("longdouble",mp.mpf(2)**-64),("倍精度",mp.mpf(2)**-53)):
    df=u*36;ds=df/abs(xs);print(name,"：x−36 の評価の誤差",mp.nstr(df,3),"→ σ_b の誤差",mp.nstr(ds,3),"→ 端点の y のずれ",mp.nstr(ds*ys,3),"（h 単位。A は物理 h=1/48：×",mp.nstr(mp.mpf(1)/48,3),"）")
