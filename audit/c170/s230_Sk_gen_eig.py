# C：M-B の平らな界面の周期の対で、余分な核を除いた ρ の重みつき S(k) の一般化固有値 S q=λ G_q q（G_q=∫ρ⁻¹qq：圧力の参照のノルム＝先に固定）
# S(k)=(|d|²/g)·M¹R⁻¹M¹ + g·C_yᵀR⁻¹C_y（R=∫ρφφ，M¹=∫φφ，C_y=∫φ_iφ_j′，g(k)・d(k) は x の Gram と微分 Gram の記号）
import sys,io,contextlib,math,time
sys.path.insert(0,'.')
from fractions import Fraction as F
import numpy as np
from scipy.linalg import eigh
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
def dpoly(p): return [k*p[k] for k in range(1,len(p))] or [F(0)]
Ny=16; OFF=24
def build(s1,s2):
    nb=Ny+6
    Cc=np.zeros((nb,nb)); ML=np.zeros((nb,nb)); MH=np.zeros((nb,nb))
    for c in range(Ny):
        cuts=sorted(set([F(0),F(1)]+[((s-c)%Ny) for s in (s1,s2) if 0<((s-c)%Ny)<1]))
        for lo,hi in zip(cuts[:-1],cuts[1:]):
            mid=c+(lo+hi)/2
            heavy=(s1<=mid<s2)
            E.N=Ny; funcs=[E.phi_cell(j,c) for j in range(Ny)]
            E.N=64
            for s in (s1,s2):
                for k in (1,2,3):
                    acc=[F(0)]
                    for m in (-1,0,1):
                        for (pa,pb,pp) in E.chi_cell_pieces(k,s+OFF,c+OFF+Ny*m):
                            if pa<=lo+(hi-lo)/2<=pb: acc=E.padd(acc,pp); break
                    funcs.append(acc)
            for i in range(nb):
                for j in range(i,nb):
                    v=E.integrate(E.pmul(funcs[i],funcs[j]),lo,hi); vf=float(v)
                    (MH if heavy else ML)[i,j]+=vf
                    if j!=i: (MH if heavy else ML)[j,i]+=vf
                for j in range(nb):
                    Cc[i,j]+=float(E.integrate(E.pmul(funcs[i],dpoly(funcs[j])),lo,hi))
    E.N=64
    return Cc,ML,MH
# x の記号
E.N=64
def cell_poly0(c): return E.phi_cell(0,c%64)
gj={};cj={}
for j in range(-6,7):
    tg=F(0);tc=F(0)
    for c in range(-8,8):
        pj=E.phi_cell(j%64,c%64); p0=E.phi_cell(0,c%64)
        tg+=E.integrate(E.pmul(p0,pj),F(0),F(1)); tc+=E.integrate(E.pmul(p0,dpoly(pj)),F(0),F(1))
    gj[j]=float(tg); cj[j]=float(tc)
def gk(k): return sum(gj[j]*math.cos(k*j) for j in range(-6,7))
def dk(k): return 2*sum(cj[j]*math.sin(k*j) for j in range(1,7))
# 連続の参照：−(ρ⁻¹q′)′+k²ρ⁻¹q=λρ⁻¹q の最小の正の固有値（P1 の細かい有限要素）
def ref_eigs(r,s1,s2,k,Ne=4000):
    h=Ny/Ne; x=(np.arange(Ne)+0.5)*h
    rho=np.where((x>=s1)&(x<s2),float(r),1.0); w=1.0/rho
    K=np.zeros((Ne,Ne)); Mw=np.zeros((Ne,Ne))
    for e in range(Ne):
        i,j=e,(e+1)%Ne
        ke=w[e]/h*np.array([[1,-1],[-1,1]])+k*k*w[e]*h/6*np.array([[2,1],[1,2]])
        me=w[e]*h/6*np.array([[2,1],[1,2]])
        for a,ia in enumerate((i,j)):
            for b,ib in enumerate((i,j)):
                K[ia,ib]+=ke[a,b]; Mw[ia,ib]+=me[a,b]
    ev=eigh(K,Mw,eigvals_only=True,subset_by_index=[0,3])
    return ev
if __name__=='__main__':
    ratios=(1.0,1e3,1e6); Nx=16
    out=[]
    for frac in (0.0,0.25,0.5,0.75):
        s1=F(a:=8)+F(frac).limit_denominator(100) if False else F(8)+F(int(frac*100),100)
        s2=s1+Ny//2
        t0=time.time(); Cc,ML,MH=build(s1,s2)
        print("s1/h=%s：グラム作成 %.0f 秒・|C+Cᵀ|=%.1e"%(float(s1),time.time()-t0,np.abs(Cc+Cc.T).max()),flush=True)
        for r in ratios:
            R=ML+r*MH; Gq=ML+MH/r; M1=ML+MH
            Ri=np.linalg.inv(R)
            row=[]; ev0=None
            for m in range(0,Nx//2+1):
                k=2*np.pi*m/Nx; g=gk(k); d=dk(k)
                S=(d*d/g)*M1@Ri@M1+g*Cc.T@Ri@Cc; S=(S+S.T)/2
                ev=eigh(S,g*Gq,eigvals_only=True)
                if m==0: ev0=ev
                lam_max=ev.max(); tol=1e-8
                ker=int(np.sum(np.abs(ev)<tol)); pos=ev[ev>=tol]
                lam=pos.min() if len(pos) else float('nan')
                row.append((m,ker,lam,lam_max))
            ref=[ref_eigs(r,float(s1),float(s2),2*np.pi*m/Nx)[0 if m>0 else 1] for m in range(0,Nx//2+1)]
            print("  r=%g（k=0 の小さい固有値 %s）："%(r,np.array2string(np.sort(ev0)[:6],precision=3))+"  ".join("k=%d:ker%d λ+=%.4g(ref %.4g,比%.3f)"%(m,ker,lam,ref[m],lam/ref[m]) for (m,ker,lam,lm),_ in zip(row,range(len(row)))),flush=True)
            out.append((float(s1),r,[(m,ker,lam,ref[m]) for (m,ker,lam,lm) in row]))
    allr=[lam/ref for (_,_,rows) in out for (m,ker,lam,ref) in rows if lam==lam]
    print("全体の λ+/λ_ref の最小=%.4f・最大=%.4f"%(min(allr),max(allr)))
    print("done")
