import mpmath as mp
from s289_geom import phi
mp.mp.dps=40
def cft(th): return mp.quad(lambda s:phi(s)*mp.cos(th*s),[-3,-2,-1,0,1,2,3])
for Nc in (8,16):
    th=2*mp.pi/Nc;d=sum(phi(mp.mpf(k))*mp.cos(k*th) for k in range(-3,4));c=cft(th)
    print("Nc",Nc,"離散 Σφ̃(k)cos(kθ)=",mp.nstr(d,15)," 連続 FT=",mp.nstr(c,15)," 比−1（半径比：離散/連続）=",mp.nstr(c/d-1,4),"→ 連続 FT で作ると節点の半径は R₀·(連続/離散の逆数) ずれ:",mp.nstr(d/c-1,4))
