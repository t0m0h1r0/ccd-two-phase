"""研究 #685 (A4b)：セルの対 M_k(s)=∫_{セル k} b″(x/h) s⁽ᵈ⁾ が、台が有限の F_k の差に書ける事（C の写しの φ）。
b は x^6 の CCD の節点の補間の残り（周期）。d=2 粘性、d=1 移流、d=0 対称勾配の交差の項。h=1。"""
import numpy as np
V=np.array([[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,2,0,0,0],[1,1,1,1,1,1],[0,1,2,3,4,5],[0,0,2,6,12,20]],float); Ci=np.linalg.inv(V)
def mono(t,d): return np.array([np.prod([j-r for r in range(d)])*t**max(j-d,0) if j>=d else 0*t for j in range(6)]).T
def jets(N):
    I=np.eye(N); Sp=np.roll(I,1,axis=1); Sm=Sp.T
    A=np.block([[7/16*(Sp+Sm)+I, -(Sp-Sm)/16],[9/8*(Sp-Sm), I-(Sp+Sm)/8]])
    X=np.linalg.solve(A,np.vstack([15/16*(Sp-Sm), 3*(Sp-2*I+Sm)])); return I,X[:N],X[N:]
g,w=np.polynomial.legendre.leggauss(12); t=(g+1)/2; w=w/2
# b：x^6 の補間の残り。節点の jet は 6 次まで厳密なので、区間 [0,1] で t^6 − Hermite(0,0,0,1,6,30)
cof=Ci @ np.array([0,0,0,1,6,30.]); bv=t**6-mono(t,0) @ cof; b1=6*t**5-mono(t,1) @ cof; b2=30*t**4-mono(t,2) @ cof
ends=[(x**6-mono(np.array([x]),0) @ cof,6*x**5-mono(np.array([x]),1) @ cof,30*x**4-mono(np.array([x]),2) @ cof) for x in (0.0,1.0)]
print("道具：b,b',b'' の節点の値",max(abs(v).max() for e in ends for v in e),"b'' の大きさ",abs(b2).max())
N=64
def shiftsum(cs):   # Σ a_k c_{i+k}
    I=np.eye(N); return sum(a*np.roll(I,-k,axis=0).T if False else a*np.roll(I,k,axis=1) for k,a in cs.items())/180
# 台が 6 の基底（係数 c）：CcdSpace の jetF・jetG・jetQ
J=(shiftsum({2:2,1:40,0:96,-1:40,-2:2}),shiftsum({2:9,1:72,-1:-72,-2:-9}),shiftsum({2:33,1:48,0:-162,-1:48,-2:33}))
loc=[np.array([J[0][c],J[1][c],J[2][c],J[0][(c+1)%N],J[1][(c+1)%N],J[2][(c+1)%N]]) for c in range(N)]
j0=N//2
for d,label in ((2,"粘性 b″s″"),(1,"移流 b″s′"),(0,"交差 b″s")):
    M=np.array([(w*b2) @ (mono(t,d) @ Ci @ loc[k]) for k in range(N)])      # M[k, j]：節点 j の基底
    col=M[:,j0]                                                             # 基底 φ_{j0} の各セル
    print(label,"ΣM",abs(col.sum()),end="")
    F=np.r_[0,np.cumsum(col)]                                              # F_k = Σ_{m<k} M_m
    far=max(abs(F[:j0-12]).max(),abs(F[j0+12:]).max())
    # F_k の多項式への値：F_k(x^p)=Σ_j x_j^p F_k(φ_j)（k=j0、φ_j は平行移動。節点の値が多項式の元）
    Fk=np.array([F[(j0-(j-j0))] for j in range(j0-14,j0+15)])
    pos=np.arange(-14,15,dtype=float)
    mom=[float(pos**p @ Fk) for p in range(6)]
    print("  台の外",f"{far:.1e}","F の積率 0..5:"," ".join(f"{m:.1e}" for m in mom),"F の最大",f"{abs(F).max():.1e}")
