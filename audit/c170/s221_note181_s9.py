# C：ノート 181 の 9 節の監査（a）(b)(c)(d）。sympy の厳密な有理数・記号。
import sympy as sp
S=sp.symbols('S',nonzero=True)
Cs=(S+1/S)/2; Ds=(S-1/S)/2
# (a) ライブラリの結合の 2 行の係数（シフトの作用素 S：(Sx)_i=x_{i+1}）から A,B を独立に作る
R=sp.Rational
# 行 1：z¹_i+7/16(z¹_{i+1}+z¹_{i−1})+1/16(z²_{i−1}−z²_{i+1})−15/16(u_{i+1}−u_{i−1})=0
A=sp.Matrix([[1+R(7,16)*(S+1/S), R(1,16)*(1/S-S)],
             [R(9,8)*(S-1/S),    1-R(1,8)*(S+1/S)]])
B=sp.Matrix([R(15,16)*(S-1/S), 3*(S-2+1/S)])
print("A−（181 の A）：",sp.simplify(A-sp.Matrix([[1+7*Cs/8,-Ds/8],[9*Ds/4,1-Cs/4]])))
print("B−（181 の B）：",sp.simplify(B-sp.Matrix([15*Ds/8,6*(Cs-1)])))
Q=(S**2+20*S+48+20/S+1/S**2)/90
Qf=(2*Cs**2+20*Cs+23)/45
print("Q（5 点）−（2C²+20C+23)/45：",sp.simplify(Q-Qf))
PZ=sp.simplify(A.inv()*B*Q)         # (P;Z)=A⁻¹BQ：A が可逆なら唯一
P_=sp.simplify(Ds*(Cs+4)/5); Z_=sp.simplify((Cs-1)*(19+11*Cs)/15)
print("A⁻¹BQ−(P;Z)（181）：",sp.simplify(PZ-sp.Matrix([P_,Z_])))
L_=sp.simplify(-sp.Rational(2,15)*(14+Cs)*Ds); F_=sp.Matrix([3*(4+Cs)/8,3*Ds/4])
print("A[I;L]−FQ：",sp.simplify(A*sp.Matrix([1,L_])-F_*Q))
print("A⁻¹F Q の成分（F から L が決まるか）：",sp.simplify((A.inv()*F_*Q)[0]),sp.simplify((A.inv()*F_*Q)[1]-L_))
# P の意味：Pz=D₁u の節点の値＝(−1,−8,0,8,1)/20 か
print("P の係数（S の冪）：",sp.Poly(sp.expand(P_*S**2),S).all_coeffs())
print("Z の係数（S の冪）：",sp.Poly(sp.expand(Z_*S**2),S).all_coeffs())
# (c) 内部で δv=0 の論証：A[δv;0]=0 すなわち (I+7C/8)δv=0 かつ Dδv=0
import itertools
m=7   # 内部の連続した m 節点で両方の式（i=1..m−2）
import numpy as np
for m in (4,5,6,8):
    # 未知 δv_0..δv_{m−1}；式：i=1..m−2 で δv_i+7/16(δv_{i+1}+δv_{i−1})=0・δv_{i+1}−δv_{i−1}=0
    rows=[]
    for i in range(1,m-1):
        r=np.zeros(m); r[i]+=1; r[i+1]+=7/16; r[i-1]+=7/16; rows.append(r)
        r=np.zeros(m); r[i+1]+=1; r[i-1]-=1; rows.append(r)
    Mt=np.array(rows); print("m=%d：零空間の次元="%m, m-np.linalg.matrix_rank(Mt))
# (e) 完全平方：−QZ = PᵀP + S₄ᵀS₄（記号。転置は S→1/S）
S4=sp.sqrt(15)*(S**2-4*S+6-4/S+1/S**2)/180
lhs=-Qf*Z_
rhs=P_.subs(S,1/S)*P_+S4.subs(S,1/S)*S4
print("(e) −QZ−(PᵀP+S₄ᵀS₄) =",sp.simplify(lhs-rhs))
