import mpmath as mp
from fractions import Fraction as F
mp.mp.dps=60
# nodal values of B6 derivatives r=0..4 at 0,1,2 (B6'''' = delta^4 B2, B6''=delta^2 B4)
D0=[F(66,120),F(26,120),F(1,120)];D1=[0,F(-50,120),F(-5,120)];D2=[F(-1),F(1,3),F(1,6)];D3=[0,1,F(-1,2)];D4=[F(6),F(-4),F(1)]
ev=lambda D,t:mp.mpf(D[0].numerator if isinstance(D[0],F) else 0)/(D[0].denominator if isinstance(D[0],F) else 1)+sum(2*mp.mpf(F(D[k]).numerator)/F(D[k]).denominator*mp.cos(k*t) for k in(1,2))
od=lambda D,t:sum(-2*mp.mpf(F(D[k]).numerator)/F(D[k]).denominator*mp.sin(k*t) for k in(1,2)) # sum D(k) e^{-ikt}= -i*2*D sin ; /i -> real
for a in(F(0),F(1,100),F(1,60),F(1,50)):
  A=mp.mpf(a.numerator)/a.denominator;o=[]
  for t in(mp.mpf('1e-3'),mp.mpf('1e-4')):
    f=ev(D0,t)+A*ev(D2,t);d=od(D1,t)+A*od(D3,t);s=ev(D2,t)+A*ev(D4,t)
    o.append((abs(d/f-t)/t**7,(s/f+t*t)/t**6,(s/f+t*t)/t**8))
  print(a,[mp.nstr(x,8) for x in o[1]],'予想',mp.nstr(mp.mpf(1)/720-A/12,8))
for d in(1,2,3):
  s=0
  for i in range(6):
    p=F(1)
    for j in range(6):
      if j!=i:p*=F(5+d-j,i-j)
    s+=abs(p)
  print('外挿の重みの絶対値の和 距離',d,s,'2乗',s*s)
