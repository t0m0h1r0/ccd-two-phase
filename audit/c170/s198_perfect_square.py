# 順 1（C）：完全平方 κ₂−κ₁²（ライブラリの係数から・sympy 厳密）・S-δ5（2 行目の流束の形）・6 次 Padé／陽の同型の有無。
import sympy as sp
c=sp.symbols('c',real=True); th=sp.symbols('theta',real=True)
# (1) ライブラリの係数から：r1: z1(1+7/8 c)+z2(−i s/8)=… の 2×2 を記号で解く（e=exp(iθ)）
e=sp.exp(sp.I*th)
a11=1+sp.Rational(7,16)*(e+1/e); a12=(1/e-e)/16; b1=sp.Rational(15,16)*(e-1/e)
a21=sp.Rational(9,8)*(e-1/e); a22=1-(e+1/e)/8; b2=3*(e-2+1/e)
det=a11*a22-a12*a21
z1=(b1*a22-a12*b2)/det; z2=(a11*b2-a21*b1)/det
# z1=iκ1・z2=−κ2（κ2≥0）
k1=sp.simplify(sp.expand_complex(sp.simplify(z1/sp.I)).rewrite(sp.cos)); k2=sp.simplify(-z2)
k1c=sp.simplify(sp.trigsimp(sp.simplify(z1/sp.I)))
q=2*c**2+20*c+23
s=sp.sin(th)
def sub_c(expr): return sp.simplify(expr.subs(sp.cos(th),c))
k1_ref=9*sp.sin(th)*(sp.cos(th)+4)/(2*sp.cos(th)**2+20*sp.cos(th)+23); k2_ref=3*(1-sp.cos(th))*(19+11*sp.cos(th))/(2*sp.cos(th)**2+20*sp.cos(th)+23)
print("(1) ライブラリの係数から解いた κ₁・κ₂ とノートの式の差（θ=0.37・0.9・2.5 の数値）：",[float(abs(sp.N((z1/sp.I-k1_ref).subs(th,t))))+float(abs(sp.N((-z2-k2_ref).subs(th,t)))) for t in (0.37,0.9,2.5)])
d=sp.simplify(sp.expand_trig(k2_ref-k1_ref**2))
d=sp.simplify(d.rewrite(sp.cos))
dd=sp.factor(sp.simplify(sp.trigsimp(d)))
print("   κ₂−κ₁²（ノートの式から・厳密）の簡約：",dd)
chk=sp.simplify(sp.expand_trig(k2_ref-k1_ref**2-15*(1-sp.cos(th))**4/(2*sp.cos(th)**2+20*sp.cos(th)+23)**2))
print("   κ₂−κ₁²−15(1−c)⁴/q² の厳密な簡約：",sp.simplify(sp.trigsimp(chk)))
# (2) 6 次 Padé・6 次陽の完全平方の有無
C=sp.cos(th)
k1p=(sp.Rational(14,9)*sp.sin(th)+sp.sin(2*th)/18)/(1+2*C/3); k2p=(sp.Rational(24,11)*(1-C)+sp.Rational(3,22)*(1-sp.cos(2*th)))/(1+4*C/11)
k1x=sp.Rational(3,2)*sp.sin(th)-sp.Rational(3,10)*sp.sin(2*th)+sp.sin(3*th)/30
k2x=3*(1-C)-sp.Rational(3,10)*(1-sp.cos(2*th))+(1-sp.cos(3*th))/45
for nm,k1_,k2_ in (("6 次 Padé",k1p,k2p),("6 次陽",k1x,k2x)):
    df=sp.simplify(sp.expand_trig(k2_-k1_**2)); df=sp.factor(sp.simplify(sp.trigsimp(sp.simplify(df.subs({sp.sin(th)**2:1-sp.cos(th)**2})))))
    print("(2) %s：κ₂−κ₁²="%nm,df)
    xs=[0.1*i for i in range(1,32)]; vals=[float(sp.N((k2_-k1_**2).subs(th,x))) for x in xs]
    print("     θ∈(0,π] の最小値 %.3e（負なら完全平方に成らない）・θ=0.5 で %.4e・先頭 θ⁸ の係数 %s"%(min(vals),float(sp.N((k2_-k1_**2).subs(th,0.5))),sp.series(k2_-k1_**2,th,0,10).removeO().coeff(th,8)))
