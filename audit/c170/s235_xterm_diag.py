# C：診断（事後・語なし）：S(k) の x の項 (|d|²/g)·M¹R⁻¹M¹ を、1/ρ の Gram G_q（M¹R⁻¹M¹ の「逆の Gram」版）に替えると λ+/k² が戻るか（#674 の D の問い (3) の切り分け）
import sys,io,contextlib,math,time
sys.path.insert(0,'.')
from fractions import Fraction as F
import mpmath as mp
with contextlib.redirect_stdout(io.StringIO()):
    import s234_Qc2 as T4
T3=T4.T3; nb=T4.nb; Ny=T4.Ny
mp.mp.dps=60
def lam_alt(Cm,ML_,MH_,r,Nc,m,alt):
    R=ML_+r*MH_; Gq=ML_+MH_/r; M1=ML_+MH_
    k=2*mp.pi*m/16; g=T3.gk(k); d=T3.dk(k)
    Lr=mp.cholesky(R)
    Y2=T3.solve_cols(Lr,mp.sqrt(g)*Cm)
    S=Y2.T*Y2
    if alt: S=S+(d*d/g)*Gq        # x の項を Gram(1/ρ) に
    else:
        Y1=T3.solve_cols(Lr,mp.sqrt(d*d/g)*M1); S=S+Y1.T*Y1
    G=g*Gq
    if Nc is not None: S=Nc.T*S*Nc; G=Nc.T*G*Nc
    S=(S+S.T)/2; G=(G+G.T)/2
    Lg=mp.cholesky(G); Z=T3.solve_cols(Lg,S); Z=T3.solve_cols(Lg,Z.T); Z=(Z+Z.T)/2
    ev=sorted([float(x) for x in mp.eigsy(Z,eigvals_only=True)])
    return [x for x in ev if x>1e-12][0]
for frac in (0,25,50,75):
    s1=F(8)+F(frac,100); s2=s1+Ny//2
    C,ML,MH=T3.build_exact(s1,s2); Cm=T3.M(C); MLm=T3.M(ML); MHm=T3.M(MH)
    D1=T4.derivs(s1,s1,s2); D2=T4.derivs(s2,s1,s2)
    for r in (mp.mpf(10)**3,mp.mpf(10)**6):
        rows=mp.matrix(4,nb)
        for j in range(nb):
            rows[0,j]=T4.tomp(D1[1][0][j])-r*T4.tomp(D1[0][0][j]); rows[1,j]=T4.tomp(D2[1][0][j])-(1/r)*T4.tomp(D2[0][0][j])
            rows[2,j]=T4.tomp(D1[1][1][j])-T4.tomp(D1[0][1][j]); rows[3,j]=T4.tomp(D2[1][1][j])-T4.tomp(D2[0][1][j])
        N2=T4.nullspace(rows)
        out=[]
        for m in (1,2,3):
            ref=(2*math.pi*m/16)**2
            out.append("k=%d:Q %.3f→%.3f／Q_c2 %.3f→%.3f"%(m,lam_alt(Cm,MLm,MHm,r,None,m,False)/ref,lam_alt(Cm,MLm,MHm,r,None,m,True)/ref,lam_alt(Cm,MLm,MHm,r,N2,m,False)/ref,lam_alt(Cm,MLm,MHm,r,N2,m,True)/ref))
        print("s1/h=%s r=%g（x の項：M¹R⁻¹M¹→Gram(1/ρ)）："%(float(s1),float(r))+"  ".join(out),flush=True)
print("done")
