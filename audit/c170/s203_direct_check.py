# (1) 直接の評価の式の独立の検算：厳密な有理数の Ψ_k=χ̂_k（s202）と、倍精度の b−J_hb（周期の b の解析的な L_h・s199 と同じ式を N=24 で）の差
import sys, io, contextlib, numpy as np
from fractions import Fraction as F
from math import factorial
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
    from s190_exception12_1d import Space, bern
N=E.N; sp=Space(N)
def Lh_b(k,s,x):
    xi=((x-s)/N)%1.0; n=k+1
    f=lambda m: -bern(n-m,xi)/factorial(n-m) if m<=n else 0.0
    return f(0)-(4/15)*f(2)/N**2+(17/450)*f(4)/N**4
def chi_double(x,k,s):
    nodes=np.arange(N,dtype=float); Lb=np.array([Lh_b(k,s,xx) for xx in nodes]); a=sp.Q@Lb
    return sp.bfun(x,s,k)-sp.psi(x)@a
def chi_exact(x,k,s):
    c=int(np.floor(x)); t=F(x)-c; pcs=E.chi_cell_pieces(k,F(s),c)
    for (a,b,poly) in pcs:
        if a<=t<=b: return float(sum(coef*t**p for p,coef in enumerate(poly)))
for s in (F(12)+F(3,8),F(12)):
    for k in (1,2,3):
        mx=0; mxx=0
        for x in [11+0.1*i for i in range(0,60)]:
            xr=F(x).limit_denominator(1000)
            ce=chi_exact(float(xr),k,s)*N**(-k)       # b_k=N^{-k}T_k+p_k（振幅 N^{-k}）
            cd=chi_double(float(xr),k,float(s)); mx=max(mx,abs(ce-cd)); mxx=max(mxx,abs(cd))
        print("s=%s k=%d：|厳密(直接の式)×N^{-k} − 倍精度(b−J_hb)| の最大 %.2e（max|χ̂|=%.2e：相対 %.1e）"%(s,k,mx,mxx,mx/mxx))
print("--- 点ごとの比較（s=99/8・k=1：x・厳密×N^{-k}・倍精度）")
s=F(12)+F(3,8)
for x in (10.5,11.5,12.2,12.375,12.6,13.5,14.5,15.5):
    print(x, chi_exact(x,1,s)*N**-1, chi_double(x,1,float(s)))
print("--- k=2")
for x in (10.5,11.5,12.2,12.6,13.5,14.5):
    print(x, chi_exact(x,2,s)*N**-2, chi_double(x,2,float(s)))
print("--- 差の分布 s=99/8 k=1")
rows=[]
for i in range(0,60):
    x=11+0.1*i; xr=float(F(x).limit_denominator(1000)); rows.append((abs(chi_exact(xr,1,s)*N**-1-chi_double(xr,1,float(s))),xr))
rows.sort(reverse=True); print(rows[:6])
