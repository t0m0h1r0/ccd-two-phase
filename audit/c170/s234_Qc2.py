# C：Q_c2＝(C1) ∂p の比 ＋ (C2) q″ の連続（Ψ_2 の係数＝0）。#640 7878093760 に固定した式と語。s233 の道具を使う。
import sys,io,contextlib,math,time
sys.path.insert(0,'.')
from fractions import Fraction as F
import mpmath as mp
with contextlib.redirect_stdout(io.StringIO()):
    import s233_Sk_mp as T3
E=T3.E; Ny=T3.Ny; OFF=T3.OFF; nb=T3.nb; dpoly=T3.dpoly
mp.mp.dps=60
def derivs(s,s1,s2):
    c0=int(s//1); ts0=s-c0
    out={}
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
        d1=[];d2=[]
        for p in funcs:
            q1=dpoly(p); q2=dpoly(q1)
            d1.append(sum(co*ts**kk for kk,co in enumerate(q1))); d2.append(sum(co*ts**kk for kk,co in enumerate(q2)))
        out[side]=(d1,d2)
    return out
def tomp(x): return mp.mpf(x.numerator)/x.denominator
def nullspace(rows):
    """rows: m×nb の mp 行列 → nb×(nb−m) の零空間（ガウス消去・全ピボット）"""
    A=[[rows[i,j] for j in range(nb)] for i in range(rows.rows)]; m=len(A); piv=[]
    used=[]
    for i in range(m):
        # 行 i：使っていない列で最大
        j=max((j for j in range(nb) if j not in used),key=lambda j:abs(A[i][j]))
        used.append(j)
        for i2 in range(m):
            if i2!=i:
                f=A[i2][j]/A[i][j]; A[i2]=[A[i2][c]-f*A[i][c] for c in range(nb)]
    free=[j for j in range(nb) if j not in used]
    N=mp.zeros(nb,len(free))
    for c_,j in enumerate(free):
        N[j,c_]=1
        for i,jp in enumerate(used): N[jp,c_]=-A[i][j]/A[i][jp]
    return N
if __name__=='__main__':
    for frac in (0,25,50,75):
        s1=F(8)+F(frac,100); s2=s1+Ny//2
        t0=time.time(); C,ML,MH=T3.build_exact(s1,s2)
        Cm=T3.M(C); MLm=T3.M(ML); MHm=T3.M(MH)
        D1=derivs(s1,s1,s2); D2=derivs(s2,s1,s2)
        for r in (mp.mpf(1),mp.mpf(10)**3,mp.mpf(10)**6):
            rows1=mp.matrix(2,nb); rows2=mp.matrix(2,nb)
            for j in range(nb):
                rows1[0,j]=tomp(D1[1][0][j])-r*tomp(D1[0][0][j]); rows1[1,j]=tomp(D2[1][0][j])-(1/r)*tomp(D2[0][0][j])
                rows2[0,j]=tomp(D1[1][1][j])-tomp(D1[0][1][j]); rows2[1,j]=tomp(D2[1][1][j])-tomp(D2[0][1][j])
            if float(r)==1.0:
                # (T2) 既知の答え：1 階の跳び（Ψ_1=1・他 0）・2 階の跳び（Ψ_2=1・他 0）
                j1=[float(rows1[0,j]) for j in range(nb)]; j2=[float(rows2[0,j]) for j in range(nb)]
                ok1=max(abs(j1[j]) for j in range(nb) if j!=Ny)<1e-12 and abs(j1[Ny]-1)<1e-12
                ok2=max(abs(j2[j]) for j in range(nb) if j!=Ny+1)<1e-12 and abs(j2[Ny+1]-1)<1e-12
                print("  (T2) s1/h=%s：1 階の跳び＝Ψ_1 のみ 1：%s・2 階の跳び＝Ψ_2 のみ 1：%s"%(float(s1),ok1,ok2),flush=True)
            N1=nullspace(rows1)
            rows=mp.matrix(4,nb)
            for j in range(nb):
                rows[0,j]=rows1[0,j]; rows[1,j]=rows1[1,j]; rows[2,j]=rows2[0,j]; rows[3,j]=rows2[1,j]
            N2=nullspace(rows)
            line=[]
            for m in (1,2,3,4,5):
                k=2*math.pi*m/16; ref=k*k
                l1,_=T3.lam_pos(Cm,MLm,MHm,r,N1,m); l2,_=T3.lam_pos(Cm,MLm,MHm,r,N2,m)
                line.append((m,l1/ref,l2/ref))
            print("s1/h=%s r=%g：λ+/k²（Q_c／Q_c2）  "%(float(s1),float(r))+"  ".join("k=%d:%.4f／%.4f"%x for x in line),"  [%.0f s]"%(time.time()-t0),flush=True)
    print("done")
