# C：その 180 の 3：−D₂=L₀+L₀WL₀ をライブラリの係数から（周期・h=1）。L₀=標準の 3 点（−1,2,−1）・W=(4C+11)/(180Q)
import sympy as sp
S=sp.symbols('S',nonzero=True); c=sp.symbols('c')
R=sp.Rational
# ライブラリの行 → (P;Z)=A⁻¹B（u を直接入れる）：D₂ 記号 = Z/Q
A=sp.Matrix([[1+R(7,16)*(S+1/S), R(1,16)*(1/S-S)],[R(9,8)*(S-1/S),1-R(1,8)*(S+1/S)]])
B=sp.Matrix([R(15,16)*(S-1/S), 3*(S-2+1/S)])
sol=sp.simplify(A.inv()*B)           # (D₁,D₂ の記号：u→(z¹,z²))
D2=sp.simplify(sol[1]); D1=sp.simplify(sol[0])
Cs=(S+1/S)/2
L0=-(S-2+1/S)                           # 標準の −Δ_h（記号 2−2c）
Qf=(2*Cs**2+20*Cs+23)/45
W=(4*Cs+11)/(180*Qf)
print("−D₂ −(L₀+L₀WL₀)（ライブラリの行から直に・記号）=",sp.simplify(-D2-(L0+L0*W*L0)))
print("D₂ の記号（c=(S+1/S)/2）=",sp.factor(sp.simplify(D2.subs(S,sp.symbols('x')))) if False else sp.simplify(sp.simplify(D2)*(2*Cs**2+20*Cs+23)).expand())
# W の c への依り・単調・端の値
Wc=(4*c+11)/(4*(2*c**2+20*c+23))
print("W(c)=",Wc," W(1)=",Wc.subs(c,1)," W(−1)=",Wc.subs(c,-1))
num=sp.simplify(sp.diff(Wc,c)*(4*(2*c**2+20*c+23))**2); print("dW/dc の分子=",sp.factor(num),"（c∈[−1,1] で負：判別式",sp.discriminant(sp.expand(num),c),"<0）")
print("I/12 ≼ W ≼ 7I/20（c∈[−1,1]：S=e^{iθ}，c=cosθ）：W の最小・最大 =",Wc.subs(c,1),Wc.subs(c,-1))
# 環 N=24 で行列の恒等式（厳密）
N=24
def circ(cf):
    M=sp.zeros(N,N)
    for k,v in cf.items():
        for i in range(N): M[i,(i+k)%N]+=v
    return M
I=sp.eye(N); Cc=(circ({1:1})+circ({-1:1}))/2; Dd=(circ({1:1})-circ({-1:1}))/2
Qm=(2*Cc**2+20*Cc+23*I)/45
Am=sp.Matrix(sp.BlockMatrix([[I+7*Cc/8,-Dd/8],[9*Dd/4,I-Cc/4]])); Bm=sp.Matrix(sp.BlockMatrix([[15*Dd/8],[6*(Cc-I)]]))
X=Am.LUsolve(Bm)        # u→(z¹;z²)
D2m=X[N:,:]
L0m=2*I-circ({1:1})-circ({-1:1})
Wm=(4*Cc+11*I)*(180*Qm).inv()
print("環 N=24：−D₂−(L₀+L₀WL₀) の最大|成分|（厳密）=",max(abs(x) for x in (-D2m-(L0m+L0m*Wm*L0m))))
# W の核の減衰（Q⁻¹ の尾）：行 0 の成分
row=[float(Wm[0,j]) for j in range(0,8)]
print("W の行 0（j=0..7）=",[round(x,6) for x in row])
# 作用素 W のスペクトルの端（環）
import numpy as np
ev=np.linalg.eigvalsh(np.array(Wm.evalf(30),float)); print("W の固有値の最小・最大（N=24）=",ev.min(),ev.max()," 1/12=",1/12," 7/20=",7/20)
