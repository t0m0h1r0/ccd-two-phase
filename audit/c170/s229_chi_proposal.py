# C：その 186 の新しい案 Ψ̃_{k,j}=χ_j(τ)[b_k(ν)−J^{2D}b_k]（反証の候補 (a)(d)）を既存の Ψ_{k,q}=(I−J)[q(τ)b_k] と比べる（斜め 30°・点の標本の最小 2 乗）
import sys,io,contextlib,math
sys.path.insert(0,'.')
import numpy as np, sympy as sp
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
E.N=64
# φ̃_0 のセル c' (−3..2) 上の多項式（t=x−c'）
P0={cp:np.array([float(v) for v in E.phi_cell(0,cp%64)]) for cp in range(-3,3)}
def phi0(u):
    u=np.asarray(u,float); out=np.zeros_like(u)
    c=np.floor(u).astype(int); t=u-c
    for cp,co in P0.items():
        m=(c==cp)
        if m.any(): out[m]=np.polyval(co[::-1],t[m])
    return out
def phimat(X,idx): return np.stack([phi0(X-i) for i in idx],1)     # 点×節点
lam={0:1.0,2:-4/15,4:17/450}
xs,ys=sp.symbols('x y')
def LPfun(expr):
    LP=0
    for a,la in lam.items():
        for b,lb in lam.items():
            LP+=la*lb*sp.diff(expr,xs,a,ys,b)
    return sp.lambdify((xs,ys),LP,'numpy')
al=np.radians(30); n=(np.sin(al),np.cos(al)); tvec=(-n[1],n[0])
nodes=np.arange(5,28)
NI,NJ=np.meshgrid(nodes,nodes,indexing='ij')
def Jmat(f_LP,s,X,Y):
    """J^{2D}[g] の点での値：節点の c_ij=(L g)(x_ij)（ν_ij>0 の節点だけ・結びは + 側）"""
    c=f_LP(NI.astype(float),NJ.astype(float))*((n[0]*NI+n[1]*NJ-s)>=0)
    return np.einsum('pi,ij,pj->p',phimat(X,nodes),c,phimat(Y,nodes))
def make_cols(s,X,Y,hat_c,hat_w=2.0,exist_q=3):
    nu=n[0]*X+n[1]*Y-s; tau=tvec[0]*X+tvec[1]*Y
    cols_new=[];cols_exist=[]
    for k in (1,2,3):
        P=(n[0]*xs+n[1]*ys-s)**k/sp.factorial(k)
        fL=LPfun(P)
        bk=np.where(nu>=0,nu**k/math.factorial(k),0.0)
        Psi=bk-Jmat(fL,s,X,Y)
        for tc in hat_c:
            chi=np.maximum(0,1-np.abs(tau-tc)/hat_w)      # 線形のヒット（partition of unity：間隔 hat_w）
            cols_new.append(chi*Psi)
        # 既存：q=((τ−τ_c)/4)^p・p≤5−k
        tau_c=hat_c[len(hat_c)//2]
        for p in range(0,6-k):
            q=((tvec[0]*xs+tvec[1]*ys-tau_c)/4)**p
            fLq=LPfun(P*q)
            qv=((tau-tau_c)/4)**p
            colq=qv*bk-Jmat(fLq,s,X,Y)
            cols_exist.append(colq)
    return np.stack(cols_new,1),np.stack(cols_exist,1)
rng=np.random.default_rng(7)
Npt=9000; X=rng.uniform(11,21,Npt); Y=rng.uniform(11,21,Npt)
Vidx=np.arange(8,25)
Vcols=np.einsum('pi,pj->pij',phimat(X,Vidx),phimat(Y,Vidx)).reshape(Npt,-1)
def orth(A,tol=1e-9):
    U,S,Vt=np.linalg.svd(A,full_matrices=False); r=int(np.sum(S>tol*S[0])); return U[:,:r],r
# 帯の中心の τ の範囲
s0=n[0]*16+n[1]*16
tau_pts=tvec[0]*X+tvec[1]*Y; hat_c=np.arange(math.floor(tau_pts.min())-1,math.ceil(tau_pts.max())+2,2.0)
print("hats：",len(hat_c),"本・τ の範囲 [%.1f,%.1f]"%(tau_pts.min(),tau_pts.max()))
# ---- (a) 可変の振幅 f=b_1(ν)·q の再現（q=(τ−τc)/4 の 1 次）
s=s0+0.31
cn,ce=make_cols(s,X,Y,hat_c)
nu=n[0]*X+n[1]*Y-s; tau=tvec[0]*X+tvec[1]*Y
tau_c=hat_c[len(hat_c)//2]
for k,nm in ((1,"b_1·q（q=(τ−τc)/4）"),(2,"b_2·q")):
    f=np.where(nu>=0,nu**k/math.factorial(k),0.0)*((tau-tau_c)/4)
    for name,cols in (("V のみ",np.zeros((Npt,0))),("V＋新しい案 χ_jΨ_k",cn),("V＋既存 Ψ_{k,q}",ce)):
        A=np.hstack([Vcols,cols]); U,r=orth(A)
        res=f-U@(U.T@f)
        print("(a) %s：%s の最小 2 乗の残差（最大）=%.3e（f の最大 %.3e）"%(nm,name,np.abs(res).max(),np.abs(f).max()))
# ---- (d) 節点の通過での空間の連続：ε_span（s0∓ε）
def span_gap(cols1,cols2):
    A1=np.hstack([Vcols,cols1]); A2=np.hstack([Vcols,cols2])
    U1,r1=orth(A1); U2,r2=orth(A2)
    sv=np.linalg.svd(U1.T@U2,compute_uv=False)
    k=min(r1,r2); return float(np.sqrt(max(0,1-sv[min(k,len(sv))-1]**2))),r1,r2
for eps in (1e-3,1e-5):
    cn1,ce1=make_cols(s0-eps,X,Y,hat_c); cn2,ce2=make_cols(s0+eps,X,Y,hat_c)
    gn=span_gap(cn1,cn2); ge=span_gap(ce1,ce2)
    print("(d) 節点（16,16）を通る s0∓%.0e：新しい案 ε_span=%.3e（階数 %d,%d）・既存 ε_span=%.3e（階数 %d,%d）"%(eps,gn[0],gn[1],gn[2],ge[0],ge[1],ge[2]))
# ---- (d) の切り分け：k ごとの新しい案の ε_span（c_k(n)：k=1,3 は 0・k=2 は −4/15）
def new_cols_k(s,kk):
    tau=tvec[0]*X+tvec[1]*Y; nu=n[0]*X+n[1]*Y-s
    P=(n[0]*xs+n[1]*ys-s)**kk/sp.factorial(kk); fL=LPfun(P)
    bk=np.where(nu>=0,nu**kk/math.factorial(kk),0.0); Psi=bk-Jmat(fL,s,X,Y)
    return np.stack([np.maximum(0,1-np.abs(tau-tc)/2.0)*Psi for tc in hat_c],1)
eps=1e-5
for kk in (1,2,3):
    g=span_gap(new_cols_k(s0-eps,kk),new_cols_k(s0+eps,kk))
    print("   新しい案 k=%d のみ：ε_span=%.3e（c_k=%s）"%(kk,g[0],{1:"0",2:"−4/15",3:"0"}[kk]))
# ---- 代わりの形（掛けてから J を当てる）：Ψ̂_{k,j}=(I−J)[χ_j(τ)b_k(ν)]・χ_j=(1−u²)⁵（C⁴ の山・u=(τ−τ_j)/W）：帯の外の尾と節点の通過
def hat_cols(s,kk,W,tcs):
    tau=tvec[0]*X+tvec[1]*Y; nu=n[0]*X+n[1]*Y-s
    P=(n[0]*xs+n[1]*ys-s)**kk/sp.factorial(kk)
    cols=[];tails=[]
    for tc in tcs:
        u=(tvec[0]*xs+tvec[1]*ys-tc)/W
        chi=(1-u**2)**5
        fL=LPfun(P*chi)
        chin=np.where(np.abs((tau-tc)/W)<1,(1-((tau-tc)/W)**2)**5,0.0)
        bk=np.where(nu>=0,nu**kk/math.factorial(kk),0.0)
        # J の節点値は |τ_ij−tc|<W の節点だけ（山の外は 0）
        colv=chin*bk-Jmat(lambda a,b,fL=fL,tc=tc,W=W: fL(a,b)*(np.abs(tvec[0]*a+tvec[1]*b-tc)<W),s,X,Y)
        cols.append(colv)
        out=np.abs(nu)>3*(abs(n[0])+abs(n[1]))+0.2
        tails.append(np.abs(colv[out&(np.abs(tau-tc)<W-1)]).max() if (out&(np.abs(tau-tc)<W-1)).any() else 0.0)
    return np.stack(cols,1),max(tails)
for W in (4.0,8.0):
    tcs=np.arange(-12.0,1.0,W/2)
    c_,tl=hat_cols(s0+0.31,2,W,tcs)
    nb_=np.abs(c_).max()
    print("(I−J)[χb_2]：山の半幅 W=%g：帯の外の尾の最大=%.3e（列の最大 %.3e）"%(W,tl,nb_))
eps=1e-5
W=8.0; tcs=np.arange(-12.0,1.0,W/2)
for kk in (1,2,3):
    c1,_=hat_cols(s0-eps,kk,W,tcs); c2,_=hat_cols(s0+eps,kk,W,tcs)
    print("   (I−J)[χb_k] k=%d の節点通過 ε_span=%.3e"%(kk,span_gap(c1,c2)[0]))
