# C：A0 の監査（n=7・厳密な有理数）。(1) L の冪等・‖L‖²=‖I−L‖²（T の ρ=1 ノルム）(2) 面 x_f=a+p+½（p=0..7）で 2B−A0 ≽ 0 の厳密な判定（A0＝切断の核のノルム）と、V_ω に直交化した A の最大固有値
import sys,io,contextlib
from fractions import Fraction as F
import mpmath as mp
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
E.N=64; mp.mp.dps=60
a=6; n=7
js=list(range(a-2,a+n+6)); nb=len(js); ix={j:i for i,j in enumerate(js)}
def gram(lo,hi):   # ∫_{a+lo}^{a+hi} φ̃_iφ̃_j（ρ=1）：セルごとに厳密
    g=[[F(0)]*nb for _ in range(nb)]
    c=a+int(lo)
    cells=[]
    x=F(lo)
    while x<hi:
        cc=int(x//1); nx=min(F(cc+1),F(hi)); cells.append((cc,x-cc,nx-cc)); x=nx
    for cc,l,h in cells:
        pol=[E.phi_cell(j%E.N,a+cc) for j in js]
        for p in range(nb):
            for q in range(p,nb):
                v=E.integrate(E.pmul(pol[p],pol[q]),l,h); g[p][q]+=v
                if q!=p: g[q][p]+=v
    return g
def mat(g): 
    M=mp.matrix(nb,nb)
    for i in range(nb):
        for j in range(nb): M[i,j]=mp.mpf(g[i][j].numerator)/g[i][j].denominator
    return M
# L（有理数）
Lset=[ix[j] for j in range(a-2,a+3)]; Fr=[ix[a+3],ix[a+4]]
GT=gram(F(0),F(n))
import sympy as sp
def sm(g): return sp.Matrix(nb,nb,lambda i,j:sp.Rational(g[i][j].numerator,g[i][j].denominator))
GTs=sm(GT)
GFF=GTs.extract(Fr,Fr); GFL=GTs.extract(Fr,Lset)
Cf=-(GFF.inv()*GFL)
Ls=sp.zeros(nb,nb)
for q,j in enumerate(Lset): Ls[j,j]=1
for p,i in enumerate(Fr):
    for q,j in enumerate(Lset): Ls[i,j]=Cf[p,q]
print("L²−L の最大|成分|（厳密）=",max(abs(x) for x in (Ls*Ls-Ls)))
# T のノルムでの ‖L‖²：GT が特異でないか
ev=mp.eigsy(mat(GT),eigvals_only=True); print("T の Gram の最小固有値",mp.nstr(min(ev),5),"（>0＝基底は T の上で一次独立）")
def sup2(M,B): # sup (cᵀMc)/(cᵀBc)：B の正の固有空間へ
    ev,U=mp.eigsy(B); keep=[i for i in range(nb) if ev[i]>mp.mpf(10)**(-40)*max(ev)]
    Uk=mp.matrix(nb,len(keep))
    for k,i in enumerate(keep):
        for p in range(nb): Uk[p,k]=U[p,i]/mp.sqrt(ev[i])
    Mw=Uk.T*M*Uk; return max(mp.eigsy(0.5*(Mw+Mw.T),eigvals_only=True))
Lm=mp.matrix(nb,nb)
for i in range(nb):
    for j in range(nb): Lm[i,j]=mp.mpf(Ls[i,j].p)/Ls[i,j].q
I=mp.eye(nb); B=mat(GT)
nL=sup2(Lm.T*B*Lm,B); nIL=sup2((I-Lm).T*B*(I-Lm),B)
print("‖L‖²=",mp.nstr(nL,12),"‖I−L‖²=",mp.nstr(nIL,12),"（B の値 1.7815）")
def psd_exact(Ms):   # 厳密な有理数の対称行列の半正定値の判定（対称ガウス消去・ゼロの軸は行が 0 でなければ不可）
    M=[[Ms[i,j] for j in range(Ms.shape[1])] for i in range(Ms.shape[0])]; m=len(M); mn=None
    A=[r[:] for r in M]; idx=list(range(m))
    while A:
        k=len(A)
        # 最大の対角の軸（負なら不可）
        d=[A[i][i] for i in range(k)]
        if min(d)<0: return False,min(d)
        p=max(range(k),key=lambda i:d[i])
        if d[p]==0:
            return all(all(x==0 for x in r) for r in A),0
        piv=d[p]
        rest=[i for i in range(k) if i!=p]
        A=[[A[i][j]-A[i][p]*A[p][j]/piv for j in rest] for i in rest]
    return True,None
Eye=sp.eye(nb); out=[]
for p in range(0,10):
    xf=F(p)+F(1,2)          # a からの位置
    # 左（x<x_f）・右（x_f≤x≤a+n）
    om=max(xf,F(n)); Bm=mat(gram(F(0),om)); GTs_om=sm(gram(F(0),om))
    GL=sm(gram(F(0),xf)) if xf>0 else sp.zeros(nb,nb)
    GR=sm(gram(xf,F(n))) if xf<n else sp.zeros(nb,nb)
    D=Ls-Eye
    A0=D.T*GL*D+Ls.T*GR*Ls
    M2=2*GTs_om-A0
    ok,wit=psd_exact(M2)
    lam=sup2(mp.matrix([[mp.mpf(A0[i,j].p)/A0[i,j].q for j in range(nb)] for i in range(nb)]),Bm)
    # V_ω に直交（φ̃_j、a+3≤j≤a+n−3）
    V=[ix[j] for j in range(a+3,a+n-2)]
    # C_{v,c}=⟨φ̃_v,K(c)⟩：K=Lc·φ̃ − 1_left c·φ̃
    Cm=(GTs_om.extract(V,list(range(nb)))*Ls) - (sm(gram(F(0),xf)).extract(V,list(range(nb))) if xf>0 else sp.zeros(len(V),nb))
    GVV=GTs_om.extract(V,V)
    Ap=A0-Cm.T*GVV.inv()*Cm
    lamp=sup2(mp.matrix([[mp.mpf(Ap[i,j].p)/Ap[i,j].q for j in range(nb)] for i in range(nb)]),Bm)
    out.append((p,ok,float(2*lam),float(2*lamp)))
    print("面 x_f=a+%d+½：2B−A0 ≽ 0（厳密）=%s・sup|H|²/(VD)：直交化なし=%.4f・V_ω に直交=%.4f"%(p,ok,2*lam,2*lamp),flush=True)
