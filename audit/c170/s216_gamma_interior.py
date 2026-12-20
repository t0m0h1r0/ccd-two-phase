# B の判断：Γ ブロックの内部の面の |H_F|²/(V_FD_ω) の上限（密度比 r=1/1e3/1e6・膜 δ=1/8・1/128・離れた 2 界面）。厳密な有理数のグラム→mpmath 100 桁。
# 構成：T＝エルミート要素 [a,a+7]（ρ=1・通常の φ̃ だけ）・Γ＝T の右（界面 s₁=a+10.3・s₂）。核 K_F=L_Fw−I_{x<x_f}w（x_f=a+7.5+κ）・ω=[a,x_f]・e は ω に完全に入る V_Γ の関数（φ̃_j・界面関数）に直交する ω 内の任意の関数。
# sup|H|²/(VD)=2·λ_max(A,B)・A=(Lc−I)ᵀ[G−G_V G_V⁻¹G_Vᵀ](Lc−I)・B=G（w の ω での Gram）。w の係数は全て自由（min の分母を含む）。
import sys, io, contextlib, os
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
from fractions import Fraction as F
import mpmath as mp
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
E.N=64
mp.mp.dps=100
a0=6; n=7
def build(s1,s2,r,ncell):
    a=a0
    jlist=list(range(a-4,a+ncell+4))           # φ̃_j
    cells=list(range(a,a+ncell))
    # 基底：φ̃_j（j∈jlist）・Ψ_k(s1)・Ψ_k(s2)（k=1..3）
    nb=len(jlist)+6
    cuts_cell={}
    for c in cells:
        cuts=[F(0),F(1),F(1,2)]
        for s in (s1,s2):
            rel=s-c
            if 0<rel<1: cuts.append(rel)
        cuts=sorted(set(cuts)); cuts_cell[c]=cuts
    pieces=[]   # (x_lo,x_hi,gram)
    for c in cells:
        cuts=cuts_cell[c]
        # 各基底の区分多項式（t=x−c）
        funcs=[]
        for j in jlist: funcs.append([(lo,hi,E.phi_cell(j%E.N,c)) for lo,hi in zip(cuts[:-1],cuts[1:])])
        for s in (s1,s2):
            for k in (1,2,3):
                pcs=E.chi_cell_pieces(k,s,c); fp=[]
                for lo,hi in zip(cuts[:-1],cuts[1:]):
                    mid=(lo+hi)/2
                    for (pa,pb,pp) in pcs:
                        if pa<=mid<=pb: fp.append((lo,hi,pp)); break
                funcs.append(fp)
        for ip,(lo,hi) in enumerate(zip(cuts[:-1],cuts[1:])):
            mid=c+(lo+hi)/2; rho=F(r) if (s1<=mid<=s2) else F(1)
            polys=[f[ip][2] for f in funcs]
            g=[[F(0)]*nb for _ in range(nb)]
            for x_ in range(nb):
                for y_ in range(x_,nb):
                    v=rho*E.integrate(E.pmul(polys[x_],polys[y_]),lo,hi); g[x_][y_]=v; g[y_][x_]=v
            pieces.append((c+lo,c+hi,g))
    return jlist,pieces,nb
def tomp(g):
    nb=len(g); M=mp.matrix(nb,nb)
    for i in range(nb):
        for j in range(nb): M[i,j]=mp.mpf(g[i][j].numerator)/mp.mpf(g[i][j].denominator)
    return M
def gram_upto(pieces,xf,nb):
    g=[[F(0)]*nb for _ in range(nb)]
    for lo,hi,gp in pieces:
        if hi<=xf:
            for i in range(nb):
                for j in range(nb): g[i][j]+=gp[i][j]
    return g
def job(a_):
    name,s1,s2,r=a_; a=a0; ncell=24 if name.startswith("離れ") else 18
    jlist,pieces,nb=build(s1,s2,r,ncell)
    nj=len(jlist); idx={j:i for i,j in enumerate(jlist)}
    GT=tomp(gram_upto(pieces,F(a+7),nb))
    # L_F：左 j=a−4..a+2・自由 j=a+3,a+4（T のグラム：ρ=1）
    L=[idx[j] for j in range(a-4,a+3)]; Fr=[idx[a+3],idx[a+4]]
    GFF=mp.matrix(2,2); GFL=mp.matrix(2,len(L))
    for p,i in enumerate(Fr):
        for q,i2 in enumerate(Fr): GFF[p,q]=GT[i,i2]
        for q,j in enumerate(L): GFL[p,q]=GT[i,j]
    Cf=mp.matrix(2,len(L))
    for q in range(len(L)):
        col=mp.matrix(2,1)
        for p in range(2): col[p]=GFL[p,q]
        sol=mp.lu_solve(GFF,col)
        for p in range(2): Cf[p,q]=-sol[p]
    Lc=mp.zeros(nb,nb)
    for q,j in enumerate(L): Lc[j,j]=1
    for p,i in enumerate(Fr):
        for q,j in enumerate(L): Lc[i,j]=Cf[p,q]
    D=Lc-mp.eye(nb)
    out=[]
    xf=F(a)+F(15,2)
    while xf<=F(a+ncell)-F(4):
        Gm=tomp(gram_upto(pieces,xf,nb))
        # ω に完全に入る V_Γ の関数：φ̃_j（a≤j−3, j+3≤xf）・界面関数 Ψ(s)（s−3≥a・s+3≤xf）
        V=[idx[j] for j in jlist if (j-3>=a and F(j+3)<=xf)]
        for t,s in enumerate((s1,s2)):
            if s-3>=a and s+3<=xf: V+= [nj+3*t+k for k in range(3)]
        # P=I−G_V(G_VV)^{-1}…（グラム形式）
        if V:
            GVV=mp.matrix(len(V),len(V))
            for p,i in enumerate(V):
                for q,j in enumerate(V): GVV[p,q]=Gm[i,j]
            # G_ω[:,V]
            Proj=mp.zeros(nb,nb)
            # S=G−G[:,V]GVV⁻¹G[V,:]
            GV=mp.matrix(nb,len(V))
            for p in range(nb):
                for q,j in enumerate(V): GV[p,q]=Gm[p,j]
            X=mp.matrix(len(V),nb)
            for p in range(nb):
                col=mp.matrix(len(V),1)
                for q,j in enumerate(V): col[q]=Gm[j,p]
                sol=mp.lu_solve(GVV,col)
                for q in range(len(V)): X[q,p]=sol[q]
            S=Gm-GV*X
        else: S=Gm
        A=D.T*S*D
        # B=Gm（特異）：Gm の正の固有空間へ制限して一般化固有値
        ev,U=mp.eigsy(Gm)
        keep=[i for i in range(nb) if ev[i]>mp.mpf(10)**(-60)*max(ev)]
        Uk=mp.matrix(nb,len(keep)); 
        for c_,i in enumerate(keep):
            for p in range(nb): Uk[p,c_]=U[p,i]/mp.sqrt(ev[i])
        Mw=Uk.T*A*Uk                          # B^{-1/2} A B^{-1/2}（B の正の固有空間の上）
        lam=max(mp.eigsy(0.5*(Mw+Mw.T),eigvals_only=True))
        out.append((float(xf-a),float(2*lam),len(keep)))
        xf+=1
    return (name,float(s1-a),float(s2-s1),r,out)
if __name__=='__main__':
    a=a0
    cfgs=[]
    for r in (1,1000,10**6):
        s1=F(a)+F(103,10)
        cfgs.append(("膜 δ=1/8",s1,s1+F(1,8),r)); cfgs.append(("膜 δ=1/128",s1,s1+F(1,128),r)); cfgs.append(("離れた 2 界面（5 セル）",s1,s1+5,r))
    with Pool(9) as pool: res=pool.map(job,cfgs,chunksize=1)
    with open('s216_gamma_interior.out','w') as f:
        for name,s1,dl,r,out in res:
            f.write("%s r=%g：面の位置 x_f−a と sup|H|²/(VD)：%s\n"%(name,r,"  ".join("%.1f:%.4g(階数%d)"%(x,v,k) for x,v,k in out)))
    print("done")
