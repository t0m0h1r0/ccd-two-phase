# 周期の区分多項式（2 界面）：∫w dx − hΣ_j w_j = Σ_i Σ_{m=0}^{5} e_m(α_i) h^{m+1} F_m^i・e_m(α)=B_{m+1}(1−α)/(m+1)!（節点が s に一致する時は右側に数える）の検算
import numpy as np, mpmath as mp
from numpy.polynomial import polynomial as Pn
from math import factorial
rng=np.random.default_rng(5); N=32; h=1/N; k1,k2=6,22
for (a1,a2) in ((0.3,0.7),(0.0,0.45),(0.9,0.1)):
    s1=(k1+a1)*h; s2=(k2+a2)*h
    pa=rng.normal(size=6); pb=rng.normal(size=6)
    fa=lambda x:Pn.polyval(x-s1,pa); fb=lambda x,sh=0:Pn.polyval(x-s2,pb)
    xs=np.arange(N)*h; inA=(xs>=s1-1e-15)&(xs<s2-1e-15)
    xb=np.where(xs<s1-1e-15,xs+1.0,xs)
    w=np.where(inA,fa(xs),fb(xb))
    # 厳密な ∫：A=[s1,s2) の pa・B=[s2,s1+1) の pb
    ia=Pn.polyint(pa); ib=Pn.polyint(pb)
    integ=Pn.polyval(s2-s1,ia)-Pn.polyval(0,ia)+Pn.polyval(s1+1-s2,ib)-Pn.polyval(0,ib)
    # 跳び F_m^1=(右)A−(左)B 的：界面 1：右＝A（s1 まわり）・左＝B（x+1 で評価）；界面 2：右＝B・左＝A
    def der(p,sc,x,m): 
        c=Pn.polyder(p,m) if m else p; return Pn.polyval(x-sc,c)
    F1=[der(pa,s1,s1,m)-der(pb,s2,s1+1,m) for m in range(6)]
    F2=[der(pb,s2,s2,m)-der(pa,s1,s2,m) for m in range(6)]
    e=lambda m,a:float(mp.bernpoly(m+1,1-a))/factorial(m+1)
    corr=sum(e(m,a1)*h**(m+1)*F1[m]+e(m,a2)*h**(m+1)*F2[m] for m in range(6))
    print("α=(%.1f,%.1f)：∫−hΣ=%.6e  式=%.6e  差=%.2e"%(a1,a2,integ-h*w.sum(),corr,abs(integ-h*w.sum()-corr)))
