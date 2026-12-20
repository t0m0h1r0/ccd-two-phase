# C：(i) N_y=N_x=N∈{16,32,64} の S(k) の λ+/(kh)²（Q・Q_c・拡張精度）と (ii) MAC の対照。線と語は #640 7878184442 に固定。
import sys,io,contextlib,math,time
sys.path.insert(0,'.')
from fractions import Fraction as F
import mpmath as mp
import numpy as np
from scipy.linalg import eigh
with contextlib.redirect_stdout(io.StringIO()):
    import s233_Sk_mp as T3
E=T3.E; OFF=T3.OFF; dpoly=T3.dpoly
mp.mp.dps=60
CHI=64
def iszero(p): return all(v==0 for v in p)
def build_exact(Ny,s1,s2):
    nb=Ny+6
    C=[[F(0)]*nb for _ in range(nb)]; ML=[[F(0)]*nb for _ in range(nb)]; MH=[[F(0)]*nb for _ in range(nb)]
    for c in range(Ny):
        cuts=sorted(set([F(0),F(1)]+[((s-c)%Ny) for s in (s1,s2) if 0<((s-c)%Ny)<1]))
        for lo,hi in zip(cuts[:-1],cuts[1:]):
            mid=c+(lo+hi)/2; heavy=(s1<=mid<s2)
            E.N=Ny; funcs=[E.phi_cell(j,c) for j in range(Ny)]
            E.N=CHI
            for s in (s1,s2):
                for k in (1,2,3):
                    acc=[F(0)]
                    for m in (-1,0,1):
                        for (pa,pb,pp) in E.chi_cell_pieces(k,s+OFF,c+OFF+Ny*m):
                            if pa<=(lo+hi)/2<=pb: acc=E.padd(acc,pp); break
                    funcs.append(acc)
            nz=[i for i in range(nb) if not iszero(funcs[i])]
            dfs={i:dpoly(funcs[i]) for i in nz}
            A=MH if heavy else ML
            for ii,i in enumerate(nz):
                for j in nz[ii:]:
                    v=E.integrate(E.pmul(funcs[i],funcs[j]),lo,hi)
                    A[i][j]+=v
                    if j!=i: A[j][i]+=v
                for j in nz:
                    C[i][j]+=E.integrate(E.pmul(funcs[i],dfs[j]),lo,hi)
    E.N=64
    return C,ML,MH
def lam_pos(Cm,ML_,MH_,r,Nc,m,N,nb,lump=False):
    R=ML_+r*MH_; Gq=ML_+MH_/r; M1=ML_+MH_
    k=2*mp.pi*m/N; g=T3.gk(k); d=T3.dk(k)
    if lump:
        def L(A):
            Z=mp.zeros(nb,nb)
            for i in range(nb): Z[i,i]=sum(A[i,j] for j in range(nb))
            return Z
        R=L(R); M1=L(M1); Gq=L(Gq)
        if min(R[i,i] for i in range(nb))<=0 or min(Gq[i,i] for i in range(nb))<=0: return None
    Lr=mp.cholesky(R)
    Y1=T3.solve_cols(Lr,mp.sqrt(d*d/g)*M1); Y2=T3.solve_cols(Lr,mp.sqrt(g)*Cm)
    S=Y1.T*Y1+Y2.T*Y2; G=g*Gq
    if Nc is not None: S=Nc.T*S*Nc; G=Nc.T*G*Nc
    S=(S+S.T)/2; G=(G+G.T)/2
    Lg=mp.cholesky(G); Z=T3.solve_cols(Lg,S); Z=T3.solve_cols(Lg,Z.T); Z=(Z+Z.T)/2
    ev=sorted([float(x) for x in mp.eigsy(Z,eigvals_only=True)])
    pos=[x for x in ev if x>1e-12]
    return pos[0]
def mac(N,s1,s2,r,m,mode):
    rho=np.ones(N)
    for j in range(N):
        a,b=j,j+1
        heavy=max(0.0,min(b,float(s2))-max(a,float(s1)))
        rho[j]=1.0+(r-1.0)*heavy
    if mode=='arith': rf=(rho+np.roll(rho,-1))/2
    else: rf=2*rho*np.roll(rho,-1)/(rho+np.roll(rho,-1))
    kx=2*np.sin(np.pi*m/N)            # κ_x h
    S=np.zeros((N,N))
    for j in range(N):
        S[j,j]+=kx*kx/rho[j]+1/rf[j]+1/rf[j-1]
        S[j,(j+1)%N]-=1/rf[j]; S[j,(j-1)%N]-=1/rf[j-1]
    G=np.diag(1/rho)
    ev=eigh(S,G,eigvals_only=True)
    return [x for x in ev if x>1e-10][0]

def slopes_chi(s,s1,s2,Ny):
    nb=Ny+6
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
        E.N=CHI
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
    E.N=64
    return dl,dr
def tool_rows_and_nc(N,s1,s2,r):
    nb=N+6
    dl1,dr1=slopes_chi(s1,s1,s2,N); dl2,dr2=slopes_chi(s2,s1,s2,N)
    rows=mp.matrix(2,nb)
    for j in range(nb):
        rows[0,j]=T3.mp.mpf(dr1[j].numerator)/dr1[j].denominator-r*(mp.mpf(dl1[j].numerator)/dl1[j].denominator)
        rows[1,j]=mp.mpf(dr2[j].numerator)/dr2[j].denominator-(1/r)*(mp.mpf(dl2[j].numerator)/dl2[j].denominator)
    return rows
if __name__=='__main__':
    Ns=[int(x) for x in sys.argv[1].split(',')] if len(sys.argv)>1 else [16,32,64]
    do_rest=(len(sys.argv)<=2) or sys.argv[2]=='rest'
    res={}
    for N in Ns:
        T3.Ny=N; T3.nb=N+6
        CHI=256 if N>=64 else 64
        for alpha in (F(1,4),F(1,2)):
            s1=F(N//2)+alpha; s2=s1+N//2
            t0=time.time(); C,ML,MH=build_exact(N,s1,s2)
            Cm=T3.M(C); MLm=T3.M(ML); MHm=T3.M(MH); nb=N+6
            for r in (mp.mpf(1),mp.mpf(10)**3,mp.mpf(10)**6):
                rows=tool_rows_and_nc(N,s1,s2,r); Nc=T3.nullsp(rows)
                if float(r)==1.0:
                    print("  道具 N=%d α=%s：r=1 の拘束の行の φ̃ の跳びの最大 %.1e・Ψ_1 の跳び %s"%(N,alpha,float(max(abs(rows[0,j]) for j in range(N))),mp.nstr(rows[0,N],6)),flush=True)
                out=[]
                for m in (1,2,3):
                    ref=(2*math.pi*m/N)**2
                    lq=lam_pos(Cm,MLm,MHm,r,None,m,N,nb); lc=lam_pos(Cm,MLm,MHm,r,Nc,m,N,nb)
                    out.append((m,lq/ref,lc/ref))
                res[(N,str(alpha),float(r))]=out
                print("N=%d α=%s r=%g：λ+/(kh)²（Q／Q_c）  "%(N,alpha,float(r))+"  ".join("k=%d:%.4f／%.4f"%x for x in out),"  [%.0f s]"%(time.time()-t0),flush=True)
    if not do_rest:
        print("done"); sys.exit(0)
    print("---- MAC の対照 ----")
    for N in (16,32,64):
        for alpha in (0.25,0.5):
            s1=N//2+alpha; s2=s1+N//2
            for r in (1e3,1e6):
                for mode in ('arith','harm'):
                    vals=[mac(N,s1,s2,r,m,mode)/((2*math.pi*m/N)**2) for m in (1,2,3)]
                    print("MAC N=%d α=%g r=%g %s：λ+/(kh)² k=1,2,3 = %s"%(N,alpha,r,mode,"  ".join("%.4f"%v for v in vals)),flush=True)
    print("---- S_lump（N=16・α=0.25・参照のみ）----")
    N=16; T3.Ny=N; T3.nb=N+6; s1=F(N//2)+F(1,4); s2=s1+N//2
    C,ML,MH=build_exact(N,s1,s2); Cm=T3.M(C); MLm=T3.M(ML); MHm=T3.M(MH)
    for r in (mp.mpf(1),mp.mpf(10)**3,mp.mpf(10)**6):
        vals=[lam_pos(Cm,MLm,MHm,r,None,m,N,N+6,lump=True) for m in (1,2,3)]
        print("S_lump r=%g："%float(r)+("定義できない（行和が非正）" if any(v is None for v in vals) else "  ".join("k=%d:%.4f"%(m,v/((2*math.pi*m/N)**2)) for m,v in zip((1,2,3),vals))),flush=True)
    print("done")
