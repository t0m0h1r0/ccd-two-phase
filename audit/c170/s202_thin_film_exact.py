# B 7826874554 C の主：(1) 直接の評価の式 Ψ_k=χ̂_k/h^k（a₁=d・a₂=d²/2−4/15・a₃=d³/6−4d/15）の独立の検算（有理数の厳密な算術）・(2) 薄膜の恒等式（B₂・B₃・∫B₂²=w⁵/120・∫B₃²=2w⁷/945・J_hB_k=0）・(3) 最小と 2 番目の固有値（直交化した後の Gram・厳密な有理数→mpmath 80 桁）の w→0 と r→∞。
# 方式：CCD（ライブラリの内部の 2 行）の局所基底 φ̃_i=R_hQe_i（有限ステンシルの jet・有理数）・五次エルミート・χ̂_k=(I−J_h)T_k・T_k=(x−s)_+^k/k!。周期 N=24・h=1・膜の密度 r_f・他は 1。
import sys, mpmath as mp
from fractions import Fraction as F
mp.mp.dps=80
N=24
# 五次エルミート Φ_k(t) の係数（有理数）
def herm_basis():
    import itertools
    rows=[]
    for k in range(6):
        u0,d0,e0,u1,d1,e1=[F(1) if i==k else F(0) for i in range(6)]
        c0,c1,c2=u0,d0,e0/2
        # c3,c4,c5：[[1,1,1],[3,4,5],[6,12,20]] c = [u1−(c0+c1+c2), d1−(c1+2c2), e1−2c2]
        b=[u1-(c0+c1+c2),d1-(c1+2*c2),e1-2*c2]
        # 逆行列（有理数）：A=[[1,1,1],[3,4,5],[6,12,20]]
        A=[[F(1),F(1),F(1)],[F(3),F(4),F(5)],[F(6),F(12),F(20)]]
        # ガウスの消去
        M=[A[i]+[b[i]] for i in range(3)]
        for i in range(3):
            piv=M[i][i]; M[i]=[x/piv for x in M[i]]
            for j in range(3):
                if j!=i: f=M[j][i]; M[j]=[x-f*y for x,y in zip(M[j],M[i])]
        c3,c4,c5=M[0][3],M[1][3],M[2][3]
        rows.append([c0,c1,c2,c3,c4,c5])
    return rows
PHI=herm_basis()      # PHI[k][p]：Φ_k(t)=Σ_p PHI[k][p] t^p（データの並び：u_j,z1_j,z2_j,u_{j+1},z1_{j+1},z2_{j+1}）
Qs={-2:F(1,90),-1:F(20,90),0:F(48,90),1:F(20,90),2:F(1,90)}
z1s={-2:F(1,20),-1:F(2,5),0:F(0),1:F(-2,5),2:F(-1,20)}
z2s={-2:F(11,60),-1:F(4,15),0:F(-9,10),1:F(4,15),2:F(11,60)}
def padd(a,b):
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else F(0))+(b[i] if i<len(b) else F(0)) for i in range(n)]
def pscale(a,c): return [x*c for x in a]
def pmul(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): out[i+j]+=x*y
    return out
def phi_cell(i,c):
    """φ̃_i のセル c（x∈[c,c+1]・t=x−c）上の多項式（周期 N）"""
    jets=[]
    for node in (c,c+1):
        off=((node-i+N//2)%N)-N//2           # 周期の最短の差
        jets+= [Qs.get(off,F(0)),z1s.get(off,F(0)),z2s.get(off,F(0))]
    poly=[F(0)]*6
    for k in range(6): poly=padd(poly,pscale(PHI[k],jets[k]))
    return poly
def polypow_shift(a_shift,k):
    """(t−a)^k/k! の係数（t のべき）"""
    from math import comb, factorial
    return [F(comb(k,m))*(-a_shift)**(k-m)/factorial(k) for m in range(k+1)]
def ak(k,d):
    if k==1: return d
    if k==2: return d*d/2-F(4,15)
    if k==3: return d**3/6-F(4,15)*d
def chi_cell_pieces(k,s,c):
    """χ̂_k（k=1..3）のセル c 上の区分多項式：[(a,b,poly)]。ユーザーの直接の式：x<s で −Σ_{x_j≥s}a_k(d_j)φ̃_j・x≥s で +Σ_{x_j<s}a_k(d_j)φ̃_j（d_j=x_j−s・有限の和）"""
    import math
    best=min([s+m*N for m in (-1,0,1)],key=lambda v:abs(v-(c+F(1,2))))
    sl=best; rel=sl-c
    polyL=[F(0)]*6      # x<s の枝：−Σ_{x_j≥s}
    polyR=[F(0)]*6      # x≥s の枝：+Σ_{x_j<s}
    for j in range(math.floor(sl)-8, math.floor(sl)+10):
        xj=F(j); d=xj-sl; coef=ak(k,d)
        if coef==0: continue
        if xj>=sl: polyL=padd(polyL,pscale(phi_cell(j%N,c),-coef))
        else: polyR=padd(polyR,pscale(phi_cell(j%N,c),coef))
    cuts=[F(0),F(1)]
    if 0<rel<1: cuts=[F(0),rel,F(1)]
    pieces=[]
    for a,b in zip(cuts[:-1],cuts[1:]):
        mid=(a+b)/2
        pieces.append((a,b,polyR if mid>=rel else polyL))
    return pieces
def integrate(poly,a,b):
    return sum(c*(b**(p+1)-a**(p+1))/(p+1) for p,c in enumerate(poly))
def build_system(s1,s2,rf,m=3):
    """基底：φ̃_i（i=0..N−1）と χ̂_k(s₁)・χ̂_k(s₂)（k=1..m）。ρ＝膜 [s₁,s₂] で rf・他は 1。Gram を有理数で（セルごと・区間ごと）"""
    ncol=N+2*m
    G=[[F(0)]*ncol for _ in range(ncol)]
    for c in range(N):
        # 区間：セル c を s₁,s₂ の周期像で割る
        cuts=[F(0),F(1)]
        for s in (s1,s2):
            for mm in (-1,0,1):
                rel=s+mm*N-c
                if 0<rel<1: cuts.append(rel)
        cuts=sorted(set(cuts))
        # 各関数のこのセルの区分（共通の cuts に再分割）
        funcs=[]
        for i in range(N): funcs.append((i,[(a,b,phi_cell(i,c)) for a,b in zip(cuts[:-1],cuts[1:])]))
        idx=N
        for s in (s1,s2):
            for k in range(1,m+1):
                pcs=chi_cell_pieces(k,s,c); fp=[]
                for a,b in zip(cuts[:-1],cuts[1:]):
                    mid=(a+b)/2
                    for (pa,pb,pp) in pcs:
                        if pa<=mid<=pb: fp.append((a,b,pp)); break
                funcs.append((idx,fp)); idx+=1
        for a,b in zip(cuts[:-1],cuts[1:]):
            mid=(a+b)/2; xm=c+mid
            rho=rf if (s1<=xm<=s2) or (s1<=xm+N<=s2) or (s1<=xm-N<=s2) else F(1)
            polys={}
            for (ii,fp) in funcs:
                for (pa,pb,pp) in fp:
                    if pa==a and pb==b: polys[ii]=pp
            ids=sorted(polys)
            for x_ in ids:
                if polys[x_]==[F(0)] or all(v==0 for v in polys[x_]): continue
                for y_ in ids:
                    if y_<x_: continue
                    val=rho*integrate(pmul(polys[x_],polys[y_]),a,b)
                    G[x_][y_]+=val
                    if y_!=x_: G[y_][x_]+=val
    return G
def orth_eigs(G,m=3):
    ncol=N+2*m
    Gm=mp.matrix(ncol,ncol)
    for i in range(ncol):
        for j in range(ncol): Gm[i,j]=mp.mpf(G[i][j].numerator)/mp.mpf(G[i][j].denominator)
    A=mp.matrix(N,N); B=mp.matrix(N,2*m); C=mp.matrix(2*m,2*m)
    for i in range(N):
        for j in range(N): A[i,j]=Gm[i,j]
        for j in range(2*m): B[i,j]=Gm[i,N+j]
    for i in range(2*m):
        for j in range(2*m): C[i,j]=Gm[N+i,N+j]
    X=mp.matrix(N,2*m)
    for j in range(2*m):
        col=mp.matrix(N,1)
        for i in range(N): col[i]=B[i,j]
        sol=mp.lu_solve(A,col)
        for i in range(N): X[i,j]=sol[i]
    S=C-B.T*X
    # 列の規格化（ρ-L² のノルム：C の対角）
    d=mp.matrix(2*m,1)
    for i in range(2*m): d[i]=mp.sqrt(C[i,i])
    Sn=mp.matrix(2*m,2*m)
    for i in range(2*m):
        for j in range(2*m): Sn[i,j]=S[i,j]/(d[i]*d[j])
    ev=mp.eigsy(Sn,eigvals_only=True)
    return sorted([ev[i] for i in range(2*m)]),d
if __name__=='__main__':
    print("PHI 基底の検算：Σ_kΦ_k(t)（u 成分 k=0,3）=1：",sum(PHI[0][p]+PHI[3][p] for p in range(6)),"(t=1 で)")
