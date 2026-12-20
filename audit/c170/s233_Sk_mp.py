# C：S(k) の λ+ を拡張精度（mpmath 60 桁）・明示の逆行列なし（コレスキー＋三角の解）で取り直す。Q（自由な折れ）と Q_c（∂p の自然な界面条件）。s230・s232 と同じ設定・厳密な有理数のグラム。
import sys,io,contextlib,math,time
sys.path.insert(0,'.')
from fractions import Fraction as F
import mpmath as mp
import numpy as np
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
    import s230_Sk_gen_eig as T
mp.mp.dps=60
Ny=16; OFF=24; nb=Ny+6
dpoly=T.dpoly
def pieces_at(s,side,c,ts):
    lo,hi=(F(0),ts) if side==0 else (ts,F(1)); mid=(lo+hi)/2
    return mid
def build_exact(s1,s2):
    C=[[F(0)]*nb for _ in range(nb)]; ML=[[F(0)]*nb for _ in range(nb)]; MH=[[F(0)]*nb for _ in range(nb)]
    for c in range(Ny):
        cuts=sorted(set([F(0),F(1)]+[((s-c)%Ny) for s in (s1,s2) if 0<((s-c)%Ny)<1]))
        for lo,hi in zip(cuts[:-1],cuts[1:]):
            mid=c+(lo+hi)/2; heavy=(s1<=mid<s2)
            E.N=Ny; funcs=[E.phi_cell(j,c) for j in range(Ny)]
            E.N=64
            for s in (s1,s2):
                for k in (1,2,3):
                    acc=[F(0)]
                    for m in (-1,0,1):
                        for (pa,pb,pp) in E.chi_cell_pieces(k,s+OFF,c+OFF+Ny*m):
                            if pa<=(lo+hi)/2<=pb: acc=E.padd(acc,pp); break
                    funcs.append(acc)
            for i in range(nb):
                for j in range(i,nb):
                    v=E.integrate(E.pmul(funcs[i],funcs[j]),lo,hi)
                    A=MH if heavy else ML
                    A[i][j]+=v
                    if j!=i: A[j][i]+=v
                for j in range(nb):
                    C[i][j]+=E.integrate(E.pmul(funcs[i],dpoly(funcs[j])),lo,hi)
    E.N=64
    return C,ML,MH
def slopes(s,s1,s2):
    """界面 s の左右の微分。s が節点（整数）なら左はセル c−1 の右端 t=1・右はセル c の左端 t=0"""
    c0=int(s//1); ts0=s-c0
    dl=[F(0)]*nb; dr=[F(0)]*nb
    for side in (0,1):
        if side==0:
            if ts0==0: c=(c0-1)%Ny; ts=F(1); lo,hi=F(0),F(1)
            else: c=c0%Ny; ts=ts0; lo,hi=F(0),ts0
        else:
            c=c0%Ny; ts=ts0; lo,hi=(ts0,F(1))
        mid=(lo+hi)/2
        E.N=Ny; funcs=[E.phi_cell(j,c) for j in range(Ny)]
        E.N=64
        for ss in (s1,s2):
            for k in (1,2,3):
                acc=[F(0)]
                for m in (-1,0,1):
                    for (pa,pb,pp) in E.chi_cell_pieces(k,ss+OFF,c+OFF+Ny*m):
                        if pa<=mid<=pb: acc=E.padd(acc,pp); break
                funcs.append(acc)
        for i,p in enumerate(funcs):
            dp=dpoly(p); v=sum(co*ts**kk for kk,co in enumerate(dp))
            (dl if side==0 else dr)[i]=v
    return dl,dr
def M(a): 
    X=mp.matrix(len(a),len(a[0]))
    for i in range(len(a)):
        for j in range(len(a[0])): X[i,j]=mp.mpf(a[i][j].numerator)/a[i][j].denominator
    return X
# x の記号（厳密な係数→mp）
gj={};cj={}
E.N=64
for j in range(-6,7):
    tg=F(0);tc=F(0)
    for c in range(-8,8):
        pj=E.phi_cell(j%64,c%64); p0=E.phi_cell(0,c%64)
        tg+=E.integrate(E.pmul(p0,pj),F(0),F(1)); tc+=E.integrate(E.pmul(p0,dpoly(pj)),F(0),F(1))
    gj[j]=mp.mpf(tg.numerator)/tg.denominator; cj[j]=mp.mpf(tc.numerator)/tc.denominator
def gk(k): return sum(gj[j]*mp.cos(k*j) for j in range(-6,7))
def dk(k): return 2*sum(cj[j]*mp.sin(k*j) for j in range(1,7))
def solve_cols(L,B):   # L X = B（L は下三角・列ごとに解く）
    X=mp.matrix(B.rows,B.cols)
    for c in range(B.cols):
        col=mp.matrix(B.rows,1)
        for r_ in range(B.rows): col[r_]=B[r_,c]
        sol=mp.lu_solve(L,col)
        for r_ in range(B.rows): X[r_,c]=sol[r_]
    return X
def lam_pos(Cm,ML_,MH_,r,Nc,m):
    """Q（Nc=None）または拘束つき Q_c（Nc＝nb×(nb−2) の零空間）での最小の正の一般化固有値・核の次元"""
    R=ML_+r*MH_; Gq=ML_+MH_/r; M1=ML_+MH_
    k=2*mp.pi*m/16; g=gk(k); d=dk(k)
    Lr=mp.cholesky(R)                         # R=LLᵀ
    P1=mp.sqrt(d*d/g)*M1 if d!=0 else mp.zeros(nb,nb)
    P2=mp.sqrt(g)*Cm.T if False else None
    # S=(d²/g)M¹R⁻¹M¹+g CᵀR⁻¹C = Y1ᵀY1+Y2ᵀY2，Y=L⁻¹(√·M¹)，L⁻¹(√g·C)
    Y1=solve_cols(Lr,mp.sqrt(d*d/g)*M1); Y2=solve_cols(Lr,mp.sqrt(g)*Cm)
    S=Y1.T*Y1+Y2.T*Y2
    G=g*Gq
    if Nc is not None:
        S=Nc.T*S*Nc; G=Nc.T*G*Nc
    S=(S+S.T)/2; G=(G+G.T)/2
    Lg=mp.cholesky(G)
    Z=solve_cols(Lg,S); Z=solve_cols(Lg,Z.T)    # L⁻¹ S L⁻ᵀ
    Z=(Z+Z.T)/2
    ev=mp.eigsy(Z,eigvals_only=True)
    ev=sorted([float(x) for x in ev])
    pos=[x for x in ev if x>1e-12]
    return pos[0],sum(1 for x in ev if abs(x)<=1e-12)
def nullsp(rows):    # rows: 2×nb（mp）→ nb×(nb−2) の零空間（mp の QR 的：SVD は無いので numpy の高精度を避け、行の消去で基底を作る）
    A=rows.copy(); piv=[]
    # ガウス消去（行 2 本）：主変数 2 つを他で表す
    p1=max(range(nb),key=lambda j:abs(A[0,j])); 
    for j in range(nb): pass
    # 2 本の拘束 a1·q=0, a2·q=0：q_p1 と q_p2 を消去
    a1=[A[0,j] for j in range(nb)]; a2=[A[1,j] for j in range(nb)]
    p1=max(range(nb),key=lambda j:abs(a1[j]))
    # a2 から p1 を消す
    f=a2[p1]/a1[p1]; a2=[a2[j]-f*a1[j] for j in range(nb)]
    p2=max((j for j in range(nb) if j!=p1),key=lambda j:abs(a2[j]))
    # 自由変数：p1,p2 以外
    free=[j for j in range(nb) if j not in (p1,p2)]
    N=mp.zeros(nb,len(free))
    for c_,j in enumerate(free):
        N[j,c_]=1
        # q_p2=−a2[j]/a2[p2]·q_j（a2 の式から）→ q_p1 は a1 から
        q2=-a2[j]/a2[p2]
        q1=-(a1[j]+a1[p2]*q2)/a1[p1]
        N[p2,c_]=q2; N[p1,c_]=q1
    return N
if __name__=='__main__':
    for frac in (0,25,50,75):
        s1=F(8)+F(frac,100); s2=s1+Ny//2
        t0=time.time(); C,ML,MH=build_exact(s1,s2)
        Cm=M(C); MLm=M(ML); MHm=M(MH)
        dl1,dr1=slopes(s1,s1,s2); dl2,dr2=slopes(s2,s1,s2)
        for r in (mp.mpf(1),mp.mpf(10)**3,mp.mpf(10)**6):
            rows=mp.matrix(2,nb)
            for j in range(nb):
                rows[0,j]=mp.mpf(dr1[j].numerator)/dr1[j].denominator-(r if True else 1)*mp.mpf(dl1[j].numerator)/dl1[j].denominator
                rows[1,j]=mp.mpf(dr2[j].numerator)/dr2[j].denominator-(1/r)*mp.mpf(dl2[j].numerator)/dl2[j].denominator
            if float(r)==1.0:
                print('  道具の行：s1/h=%s の r=1 の拘束の行の非零の成分（φ̃ の跳び最大・Ψ の跳び）= %.2e・%s'%(float(s1),max(abs(rows[0,j]) for j in range(Ny)),[mp.nstr(rows[0,Ny+q],6) for q in range(6)]),flush=True)
            Nc=nullsp(rows)
            line=[]
            for m in (1,2,3,4,5):
                k=2*math.pi*m/16; ref=k*k
                lq,kq=lam_pos(Cm,MLm,MHm,r,None,m)
                lc,kc=lam_pos(Cm,MLm,MHm,r,Nc,m)
                line.append("k=%d:Q %.4f／Q_c %.4f"%(m,lq/ref,lc/ref))
            print("s1/h=%s r=%g：λ+/k²（Q／Q_c）  "%(float(s1),float(r))+"  ".join(line),"  [%.0f s]"%(time.time()-t0),flush=True)
    print("done")
