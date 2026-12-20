# C：ノート 183（PR #674）4 節の圧力の核の下界の監査：C_y=∫φ_iφ_j′ の反対称・核の次元（厳密な有理数）・B*(k) の核・d(k) の零点
import sys,io,contextlib
sys.path.insert(0,'.')
from fractions import Fraction as F
import sympy as sp, numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
def dpoly(p): return [k*p[k] for k in range(1,len(p))] or [F(0)]
def build_y(Ny,sints):
    """周期 Ny セルの環。φ̃_j は環の周期化（E.N=Ny）・Ψ_k(s) は無限の格子の局所関数（E.N=64 で評価）を周期化して加える。"""
    nb=Ny+3*len(sints)
    C=[[F(0)]*nb for _ in range(nb)]; M1=[[F(0)]*nb for _ in range(nb)]
    OFF=24
    for c in range(Ny):
        cuts=[F(0),F(1)]+[((s-c)%Ny) for s in sints if 0<((s-c)%Ny)<1]
        cuts=sorted(set(cuts))
        for lo,hi in zip(cuts[:-1],cuts[1:]):
            mid=(lo+hi)/2
            E.N=Ny
            funcs=[E.phi_cell(j,c) for j in range(Ny)]
            E.N=64
            for s in sints:
                for k in (1,2,3):
                    acc=[F(0)]
                    for m in (-1,0,1):
                        for (pa,pb,pp) in E.chi_cell_pieces(k,s+OFF,c+OFF+Ny*m):
                            if pa<=mid<=pb: acc=E.padd(acc,pp); break
                    funcs.append(acc)
            for i in range(nb):
                for j in range(nb):
                    C[i][j]+=E.integrate(E.pmul(funcs[i],dpoly(funcs[j])),lo,hi)
                    M1[i][j]+=E.integrate(E.pmul(funcs[i],funcs[j]),lo,hi)
    E.N=64
    return C,M1,nb
def S(m): return sp.Matrix(len(m),len(m),lambda i,j:sp.Rational(m[i][j].numerator,m[i][j].denominator))
for (Ny,sints,label) in ((16,[F(37,10)],"1 界面・N_y=16"),(16,[F(37,10),F(121,10)],"2 界面・N_y=16"),(15,[F(37,10),F(113,10)],"2 界面・N_y=15（奇数）"),(16,[F(37,10),F(37,10)+F(1,8)],"膜 δ=1/8・N_y=16"),(14,[F(5,2),F(23,3)],"2 界面・N_y=14")):
    C,M1,nb=build_y(Ny,sints)
    Cm=S(C)
    print("%s：n=%d（%s）・反対称 |C+Cᵀ|=%s・rank C=%d・dim ker C=%d"%(label,nb,"偶数" if nb%2==0 else "奇数",max(abs(x) for x in (Cm+Cm.T)),Cm.rank(),nb-Cm.rank()),flush=True)
    if label.startswith("2 界面・N_y=16"):
        ns=Cm.nullspace(); print("   核の基底の数=%d・各ベクトルの φ̃ 成分の非零の個数/界面成分："%len(ns),[ (sum(1 for x in v[:Ny] if x!=0), [str(v[Ny+i]) for i in range(6)]) for v in ns])
# d(k)=Σ_j e^{ikj}(φ̃_0,φ̃_j′)：奇性と零点（x 方向・一様）
E.N=64
cj={}
for j in range(-6,7):
    tot=F(0)
    for c in range(-8,8):
        p0=E.phi_cell(0,c%64) ; pj=E.phi_cell(j%64,(c)%64)
        tot+=E.integrate(E.pmul(E.phi_cell(0,(c)%64),dpoly(E.phi_cell(j%64,(c)%64))),F(0),F(1))
    cj[j]=tot
print("d(k) の係数 c_j=(φ̃_0,φ̃_j′)（j=−3..3）：",[str(cj[j]) for j in range(-3,4)],"・奇性 c_j+c_{−j}=",[str(cj[j]+cj[-j]) for j in range(1,7)])
ks=np.linspace(0,np.pi,2001); dk=np.array([sum(float(cj[j])*np.sin(k*j) for j in range(1,7)) for k in ks])
zeros=[round(float(ks[i]),4) for i in range(len(ks)-1) if dk[i]*dk[i+1]<0]
print("d(k)/2i=Σc_j sin(kj) の (0,π) の零点：",zeros," ・|d| の最小（0<k<π の端を除く）=",np.min(np.abs(dk[10:-10])))
# B*(k) の核（Nx=8，Ny=16，2 界面）を数値で
Ny=16; C,M1,nb=build_y(Ny,[F(37,10),F(121,10)])
Cf=np.array([[float(x) for x in r] for r in C]); M1f=np.array([[float(x) for x in r] for r in M1])
Nx=8; ker=[]
# x の Gram の記号 g(k)=Σ_j e^{ikj}(φ̃_0,φ̃_j)
E.N=64
gj={}
for j in range(-6,7):
    tot=F(0)
    for c in range(0,64):
        tot+=E.integrate(E.pmul(E.phi_cell(0,c),E.phi_cell(j%64,c)),F(0),F(1))
    gj[j]=tot
for m in range(Nx):
    k=2*np.pi*m/Nx
    gk=sum(float(gj[j])*np.cos(k*j) for j in range(-6,7))
    dk_=sum(float(cj[j])*np.sin(k*j) for j in range(1,7))*2
    Bs=np.vstack([dk_*M1f,gk*Cf])
    sv=np.linalg.svd(Bs,compute_uv=False)
    ker.append(int(np.sum(sv<1e-9*sv.max())))
print("B*(k) の核の次元（N_x=8：k=2πm/8，m=0..7）＝",ker,"・合計=",sum(ker),"（定数を除く：",sum(ker)-1,"）")
