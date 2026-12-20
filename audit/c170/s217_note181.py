# C の独立の実装：ノート 181 の 2〜4 節（周期でない窓 ±14・sympy 有理数・t は記号）。
import sympy as sp
t=sp.symbols('t')
NL,NR=-14,14; idx=list(range(NL,NR+1)); n=len(idx)
Qs={-2:1,-1:20,0:48,1:20,2:1}; Ps={-2:-1,-1:-8,0:0,1:8,2:1}
def band(c,d):
    M=sp.zeros(n,n)
    for i in range(n):
        for k,v in c.items():
            j=i+k
            if 0<=j<n: M[i,j]=sp.Rational(v,d)
    return M
Q=band(Qs,90); P=band(Ps,20)
# W：z 座標（窓の内部の節点 x=idx）
x=sp.symbols('x')
Wcols=[ [1]*n, [i for i in idx], [i**2-sp.Rational(8,15) for i in idx], [i**3-sp.Rational(8,5)*i for i in idx] ]
W=sp.Matrix(n,4,lambda i,j:Wcols[j][i])
c0=idx.index(0)
def Hdiag(blocks,rhoL,rhoH):
    H=sp.zeros(n,n)
    for i,k in enumerate(idx):
        H[i,i]=rhoL if k<0 else (rhoH if k>=1 else rhoL+t*(rhoH-rhoL))
    return H
dr=sp.symbols('dr',positive=True); rL=sp.symbols('rL',positive=True)
rH=rL+dr
H0=Hdiag(None,rL,rH)
Hd0=sp.zeros(n,n); Hd0[c0,c0]=-dr   # dH/dτ（dt/dτ=−1）
def Eof(H,Hd): return sp.simplify(Q.T*Hd*Q-(Q.T*H*P+P.T*H*Q))
E0=Eof(H0,Hd0)
# 窓の端の影響を避け、内部の行だけ評価：W の列を −8..8 の塊の行に限る（E は局所）
blk=[i for i,k in enumerate(idx) if -8<=k<=8]
def sub(M,rows): return M.extract(rows,rows)
def WEW(E): 
    Wb=W.extract(blk,list(range(4))); return sp.simplify(Wb.T*sub(E,blk)*Wb)
M0=WEW(E0)/dr; M0=sp.simplify(M0)
s=sp.symbols('s'); print("WᵀE₀W/Δρ（s=½−t）=",sp.simplify(M0.subs(t,sp.Rational(1,2)-s)).tolist())
# E の支持（非零の行）
nz=[idx[i] for i in range(n) if any(E0[i,j]!=0 for j in range(n))]; print("E0 支持：",min(nz),max(nz))

a_=t*(1-t)/2; b_=t*(1-t)*(1-2*t)/6
T2=sp.Matrix([[b_-2*a_,a_-b_],[a_-b_,b_]])
m=[0,t*(1-t)/2,t*(1-t)*(1-2*t)/6,-t**2*(1-t)**2/4,t*(t-1)*(2*t-1)*(3*t**2-3*t-1)/30]
C=sp.Matrix(3,3,lambda i,j:m[i+j]); V=sp.Matrix([[1,0,0],[1,1,1],[1,2,4]])
T3=sp.simplify(V.inv().T*C*V.inv())
def Hgam(T,cells):
    H=H0.copy(); Hd=Hd0.copy()
    for p,cp in enumerate(cells):
        for q,cq in enumerate(cells):
            H[idx.index(cp),idx.index(cq)]+=dr*T[p,q]
            Hd[idx.index(cp),idx.index(cq)]+=-dr*sp.diff(T[p,q],t)
    return H,Hd
for name,T,cells in (("2点",T2,[0,1]),("3点",T3,[0,1,2])):
    H,Hd=Hgam(T,cells); E=Eof(H,Hd); Wm=sp.simplify(WEW(E)/dr)
    print(name,"WᵀE_ΓW/Δρ 左上 3×3 =",sp.simplify(Wm[:3,:3]).tolist())
    print(name,"4 列目（x³）=",[sp.factor(Wm[i,3]) for i in range(4)])
    nz=[idx[i] for i in range(n) if any(E[i,j]!=0 for j in range(n))]; print(name,"E の支持",min(nz),max(nz))
    print(name,"T =",[[sp.factor(T[i,j]) for j in range(T.shape[1])] for i in range(T.shape[0])])
import numpy as np
for name,T,dm in (("2点",T2,[t,1]),("3点",T3,[t,1,1])):
    Mh=sp.diag(*dm)+T; f=sp.lambdify(t,Mh,'numpy'); d=sp.lambdify(t,sp.diag(*dm),'numpy')
    lo=1e9;arg=None; lo_dt=1e9
    for tv in np.linspace(1e-6,1,4001):
        A=np.array(f(tv),float); D=np.array(d(tv),float)
        ev=np.linalg.eigvalsh(np.diag(D.diagonal()**-.5) @ A @ np.diag(D.diagonal()**-.5))
        if ev[0]<lo: lo=ev[0];arg=tv
    print(name,"min_t λ_min(D^-1/2 M D^-1/2)=",lo,"at t=",arg)
    print(name," t=1e-6・1e-3 の値：",[float(np.linalg.eigvalsh(np.diag(np.array(d(tv),float).diagonal()**-.5) @ np.array(f(tv),float) @ np.diag(np.array(d(tv),float).diagonal()**-.5))[0]) for tv in (1e-6,1e-3,0.5,1-1e-9)])
    # 正定：行列式と主座標
    print(name,"主座標の小行列式（t 記号）：",[sp.factor(sp.simplify(Mh[:k,:k].det())) for k in range(1,Mh.shape[0]+1)])

print("---- 下界の記号の証明（先頭の小行列式）と Δρ<0 ----")
for name,T,dm,c in (("2点",T2,[t,1],sp.Rational(1,6)),("3点",T3,[t,1,1],sp.Rational(1,30))):
    Mh=sp.diag(*dm)+T-c*sp.diag(*dm)
    print(name,"M_H−c·diag の先頭の小行列式（c=%s）："%c,[sp.factor(sp.simplify(Mh[:k,:k].det())) for k in range(1,Mh.shape[0]+1)])
    # t∈(0,1] で全て ≥0 の確認：根の位置
    for k in range(1,Mh.shape[0]+1):
        d=sp.factor(sp.simplify(Mh[:k,:k].det())); 
        print("   k=%d 実根(0,1]："%k,[r for r in sp.Poly(sp.numer(sp.together(d)),t).nroots() if abs(sp.im(r))<1e-12 and 0<sp.re(r)<=1])
import numpy as np
for name,T,cells in (("2点",T2,2),("3点",T3,3)):
    f=sp.lambdify(t,T,'numpy'); d=sp.lambdify(t,sp.diag(*([t]+[1]*(cells-1))),'numpy')
    worst=1e9
    for dl in (-0.999999,-0.9,-0.5,0.5,10,1e3,1e6):
        for tv in np.linspace(0,1,801):
            H=np.eye(cells)+dl*(np.array(d(tv),float)+np.array(f(tv),float))   # ρ_L=1・Δρ=dl
            H0_=np.eye(cells)+dl*np.array(d(tv),float)
            ev=np.linalg.eigvals(np.linalg.solve(H0_,H)).real    # H_Γ vs H₀ の相対
            if dl>0 or True:
                if ev.min()<worst: worst=ev.min(); wa=(dl,tv)
        print(name,"Δρ/ρ_L=%g：min_t λ_min(H₀⁻¹H_Γ)=%.4g"%(dl,min(np.linalg.eigvals(np.linalg.solve(np.eye(cells)+dl*np.array(d(tv),float),np.eye(cells)+dl*(np.array(d(tv),float)+np.array(f(tv),float)))).real.min() for tv in np.linspace(0,1,801))))
        worst=1e9

print("---- Δρ<0（左が重い・界面は右へ）の正定値の閾値：ρ_R/ρ_L=1+Δρ/ρ_L ----")
from scipy.optimize import brentq
for name,T,cells in (("2点",T2,2),("3点",T3,3)):
    f=sp.lambdify(t,T,'numpy'); d=sp.lambdify(t,sp.diag(*([t]+[1]*(cells-1))),'numpy')
    def lam(dl):
        return min(np.linalg.eigvalsh(np.eye(cells)+dl*(np.array(d(tv),float)+np.array(f(tv),float))).min() for tv in np.linspace(0,1,2001))
    dl=brentq(lam,-0.9999999,-1e-3)   # 0 になる Δρ/ρ_L
    print(name,"min_t λ_min(H_Γ/ρ_L)=0 となる ρ_R/ρ_L =",1+dl,"（これ未満で正定値が破れる）；ρ_L/ρ_R の上限 =",1/(1+dl))
