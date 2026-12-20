# C：S(k) の最小の正の固有値の小ささの診断：圧力の空間に自然な界面条件 [ρ⁻¹∂p]=0 を課した Q_c（各界面で 1 本の線形の拘束）での λ+/λ_ref
import sys,io,contextlib,math
sys.path.insert(0,'.')
from fractions import Fraction as F
import numpy as np
from scipy.linalg import eigh, null_space
with contextlib.redirect_stdout(io.StringIO()):
    import s230_Sk_gen_eig as T

E=T.E
Ny=T.Ny; OFF=T.OFF
def slopes(s):
    """界面 s での全基底の左右の微分（左：セル内の s の直前・右：直後）"""
    c=int(s//1) % Ny; ts=s-int(s//1)
    nb=Ny+6
    dl=np.zeros(nb); dr=np.zeros(nb)
    for side in (0,1):
        # 微小幅の区間の中点で多項式を選び、その多項式の微分を s で評価
        lo,hi=(F(0),ts) if side==0 else (ts,F(1))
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
            dp=T.dpoly(p); v=float(sum(co*ts**kk for kk,co in enumerate(dp)))
            (dl if side==0 else dr)[i]=v
    return dl,dr
res=[]
for frac in (0,25,50,75):
    s1=F(8)+F(frac,100); s2=s1+Ny//2
    Cc,ML,MH=T.build(s1,s2)
    dl1,dr1=slopes(s1); dl2,dr2=slopes(s2)
    for r in (1e3,1e6):
        rows=np.vstack([dr1-r*dl1, dr2-(1.0/r)*dl2])
        Nc=null_space(rows)                      # n×(n−2)
        R=ML+r*MH; Gq=ML+MH/r; M1=ML+MH; Ri=np.linalg.inv(R)
        out=[]
        for m in range(0,8):
            k=2*np.pi*m/16; g=T.gk(k); d=T.dk(k)
            S=(d*d/g)*M1@Ri@M1+g*Cc.T@Ri@Cc; S=(S+S.T)/2
            Sc=Nc.T@S@Nc; Gc=Nc.T@(g*Gq)@Nc
            ev=eigh(Sc,Gc,eigvals_only=True)
            pos=ev[ev>1e-8]; lam=pos.min()
            ref=T.ref_eigs(r,float(s1),float(s2),k)[0 if m>0 else 1] if False else None
            out.append((m,lam,int(np.sum(np.abs(ev)<1e-8))))
        # 参照は k=1 の y 一定の固有値 k²（ρ に依らない）と k=0 の第 1 の正の固有値（0.1542）を使う
        kref=lambda m:(2*np.pi*m/16)**2 if m>0 else 0.1542
        print("s1/h=%s r=%g（拘束 2 本・次元 %d）："%(float(s1),r,Nc.shape[1])+"  ".join("k=%d:ker%d λ+/ref=%.3f"%(m,kr,lam/kref(m)) for (m,lam,kr) in out if m in (0,1,2,3,4,5)),flush=True)
print("done")
