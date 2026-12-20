# C：S1 界面が節点を通る時の V_h^Γ の空間の連続（m=3）：Ψ_k の跳びが span{φ̃} に入るか・主角 ε_span(ε)=sin θ_max(V(x_j−ε),V(x_j+ε))
import sys,io,contextlib
sys.path.insert(0,'.')
from fractions import Fraction as F
import mpmath as mp
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
    import s216_gamma_interior as G16
mp.mp.dps=120
a=G16.a0
def total_gram(s1,s2,ncell=22):
    jlist,pieces,nb=G16.build(s1,s2,1,ncell)
    g=[[F(0)]*nb for _ in range(nb)]
    for lo,hi,gp in pieces:
        for i in range(nb):
            for j in range(nb): g[i][j]+=gp[i][j]
    return jlist,nb,g

import math
def eps_for(xj,e):
    jl,nb,g=total_gram(xj-e,xj+e)
    nj=len(jl)
    Gm=mp.matrix(nb,nb)
    for i in range(nb):
        for j in range(nb): Gm[i,j]=mp.mpf(g[i][j].numerator)/g[i][j].denominator
    ph=[i for i,j in enumerate(jl) if a-2<=j<=a+22+2]
    A=ph+[nj,nj+1,nj+2]; B=ph+[nj+3,nj+4,nj+5]
    def sub(I,J):
        M=mp.matrix(len(I),len(J))
        for p,i in enumerate(I):
            for q,j in enumerate(J): M[p,q]=Gm[i,j]
        return M
    GAA=sub(A,A);GBB=sub(B,B);GAB=sub(A,B)
    LA=mp.cholesky(GAA);LB=mp.cholesky(GBB)
    def sm_(L,M):
        out=mp.matrix(M.rows,M.cols)
        for c in range(M.cols):
            col=mp.matrix(M.rows,1)
            for r_ in range(M.rows): col[r_]=M[r_,c]
            sol=mp.lu_solve(L,col)
            for r_ in range(M.rows): out[r_,c]=sol[r_]
        return out
    X=sm_(LA,GAB); Y=sm_(LB,X.T).T
    smin=min(mp.svd_r(Y,compute_uv=False))
    return mp.sqrt(max(mp.mpf(0),1-smin**2))
for name,xj in (("節点を通る（x_j=a+10）",F(a)+10),("セルの中央（a+10.5）",F(a)+F(21,2)),("セルの中（a+10.3）",F(a)+F(103,10))):
    for e in (F(1,10**5),F(1,10**7)):
        v=eps_for(xj,e)
        print("%s ε=%.0e：ε_span=%.4e・ε_span/(2ε)=%.4f"%(name,float(e),float(v),float(v/(2*mp.mpf(e.numerator)/e.denominator))),flush=True)
