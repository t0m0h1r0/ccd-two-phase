# C：M_ρ 正規化 σ の多倍長（厳密有理数の質量行列）版。M0 を Fraction で厳密に作る（s246 の mass_entry の厳密版）。
import os,sys,time
sys.argv=[sys.argv[0]]
s=open('s245_cz_theta.py').read()
i=s.index("if __name__=='__main__':")
exec(compile(s[:i].replace("def modp(x): return float(x)","def modp(x): return x"),'s245head','exec'))
from fractions import Fraction as F
def pmul_(a,b): return E.pmul(a,b)
def polyint_(p): return [F(0)]+[p[k]/(k+1) for k in range(len(p))]
def peval_(p,x):
    r=F(0)
    for c in reversed(p): r=r*x+c
    return r
def pcomp_lin(p,alpha,beta):   # p(alpha*x+beta)
    return compose(p,alpha,beta)
def region_int_exact(PA,PB,cx,cy,lo,hi):
    G=polyint_(PB)
    bps=sorted(set([F(cx),F(cx+1)]+[v for v in (cy-lo,cy+1-lo,cy-hi,cy+1-hi) if cx<v<cx+1]))
    tot=F(0)
    for a,b in zip(bps[:-1],bps[1:]):
        xm=(a+b)/2
        yl_lin=(xm+lo>cy); yh_lin=(xm+hi<cy+1)      # True なら x に依る側
        yl=xm+lo if yl_lin else F(cy); yh=xm+hi if yh_lin else F(cy+1)
        if yh<=yl: continue
        # 内側：G(yh(x)-cy)-G(yl(x)-cy)
        Gh=pcomp_lin(G,F(1),hi-cy) if yh_lin else [peval_(G,F(1))]
        Gl=pcomp_lin(G,F(1),lo-cy) if yl_lin else [peval_(G,F(0))]
        inner=padd(Gh,[-c for c in Gl])
        PAx=compose(PA,F(1),F(-cx))
        prod=pmul_(PAx,inner)
        tot+=E.integrate(prod,a,b)
    return tot
def mass_entry_exact(typ,di,dj,al):
    tot=F(0)
    for m in (-1,0,1):
        dj_=dj+m*N
        if abs(dj_-di)>9: continue
        for n in range(-8,9):
            for cx in supp_x(typ):
                pai=cellpoly_x(typ,cx); paj=cellpoly_x(typ,cx-n)
                if not (nz(pai) and nz(paj)): continue
                PA=pmul_(pai,paj)
                for cy in supp_y(typ,di):
                    pbi=cellpoly_y(typ,di,cy); pbj=cellpoly_y(typ,dj_,cy-n)
                    if not (nz(pbi) and nz(pbj)): continue
                    PB=pmul_(pbi,pbj)
                    for (lo,hi) in strips_exact[al]:
                        if cy+1-cx<=lo or cy-cx-1>=hi: continue
                        tot+=region_int_exact(PA,PB,cx,cy,lo,hi)
    return tot
strips_exact={'L':[(theta+k*N,theta+N//2+k*N) for k in (-1,0,1)],'H':[(theta+N//2+k*N,theta+(k+1)*N) for k in (-1,0,1)]}
if __name__=='__main__' and os.environ.get('FULL')!='1':
    X=[('u',)+a for a in DU]+[('v',)+a for a in DV]
    t0=time.time()
    for (a,b) in ((10,10),(10,12),(20,25)):
        ta,da,aa=X[a]; tb,db,ab=X[b]
        if ta==tb and aa==ab:
            v=mass_entry_exact(ta,da,db,aa); print(a,b,float(v),"%.1fs"%(time.time()-t0),flush=True)

def main_full():
    import mpmath as mp
    mp.mp.dps=60
    X=[('u',)+a for a in DU]+[('v',)+a for a in DV]
    nX=len(X); t0=time.time()
    M0=[[F(0)]*nX for _ in range(nX)]
    for a,(ta,da,aa) in enumerate(X):
        for b in range(a,nX):
            tb,db,ab=X[b]
            if ta!=tb or aa!=ab: continue
            v=mass_entry_exact(ta,da,db,aa); M0[a][b]=v; M0[b][a]=v
    print("厳密な M0 を作った：%.0fs"%(time.time()-t0),flush=True)
    import numpy as np
    fn='s246_M0_N%d_th%s.npy'%(N,os.environ.get('TH','1/2').replace('/','_'))
    Md=np.load(fn); err=max(abs(float(M0[a][b])-Md[a,b]) for a in range(nX) for b in range(nX))
    print("道具の行：厳密 M0 と倍精度 M0 の最大差 %.2e"%err,flush=True)
    qidx_={dofa:i for i,dofa in enumerate(DP)}
    nQ=len(DP)
    B=[[F(0)]*nX for _ in range(nQ)]
    for jx,(typ,d,al) in enumerate(X):
        if (d%N,al) in qidx_: B[qidx_[(d%N,al)]][jx]+=1
        d2=(d-1)%N if typ=='u' else (d+1)%N
        if (d2,al) in qidx_: B[qidx_[(d2,al)]][jx]-=1
    R=[r[:] for r in B]; piv=[]; rk=0
    for c in range(nX):
        p=None
        for r_ in range(rk,nQ):
            if R[r_][c]!=0: p=r_;break
        if p is None: continue
        R[rk],R[p]=R[p],R[rk]; inv=1/R[rk][c]; R[rk]=[x*inv for x in R[rk]]
        for r_ in range(nQ):
            if r_!=rk and R[r_][c]!=0:
                f=R[r_][c]; R[r_]=[x-f*y for x,y in zip(R[r_],R[rk])]
        piv.append(c); rk+=1
    free=[c for c in range(nX) if c not in piv]
    Z=[]
    for fc in free:
        v=[F(0)]*nX; v[fc]=F(1)
        for i,pc in enumerate(piv): v[pc]=-R[i][fc]
        Z.append(v)
    print("rank B=%d・dim Z=%d"%(rk,len(Z)),flush=True)
    isH=[al=='H' for (t,d,al) in X]
    def Gmat(selH):
        MZ=[[sum(M0[a][b]*z[b] for b in range(nX) if M0[a][b]!=0 and isH[b]==selH) if isH[a]==selH else F(0) for a in range(nX)] for z in Z]
        return [[sum(Z[i][a]*MZ[j][a] for a in range(nX) if MZ[j][a]!=0) for j in range(len(Z))] for i in range(len(Z))]
    GL=Gmat(False); GH=Gmat(True)
    uni=[F(1) if t=='u' else F(0) for (t,d,al) in X]
    uMu_L=sum(uni[a]*M0[a][b]*uni[b] for a in range(nX) for b in range(nX) if not isH[a] and not isH[b])
    uMu_H=sum(uni[a]*M0[a][b]*uni[b] for a in range(nX) for b in range(nX) if isH[a] and isH[b])
    print("道具の行（厳密）：uᵀM_L u=%s・uᵀM_H u=%s（既知 c2−c1=%s）等号=%s"%(uMu_L,uMu_H,N//2,uMu_L==N//2 and uMu_H==N//2),flush=True)
    k=len(Z)
    def tomp(Mq): return mp.matrix([[mp.mpf(x.numerator)/mp.mpf(x.denominator) for x in row] for row in Mq])
    GLm=tomp(GL); GHm=tomp(GH)
    Zm_=mp.matrix(nX,k)
    for j in range(k):
        for a in range(nX): Zm_[a,j]=mp.mpf(Z[j][a].numerator)/mp.mpf(Z[j][a].denominator)
    for r in (1,10**6):
        G=GLm+r*GHm
        w,V=mp.eigsy(G)
        ws=sorted([w[i] for i in range(k)]); wmax=ws[-1]
        rel=[ws[i]/wmax for i in range(k)]
        print("  r=%g G の固有値/最大（小さい順 14）："%r,[mp.nstr(x,3) for x in rel[:14]],flush=True)
        mid=[mp.nstr(x,3) for x in rel if mp.mpf(10)**-40<x<mp.mpf(10)**-25]
        keep=[i for i in range(k) if w[i]/wmax>mp.mpf(10)**-40]
        print("  r=%g 落とす方向 %d・読めない（1e-40〜1e-25）の値 %s"%(r,k-len(keep),mid if mid else "無し"),flush=True)
        for (dn,dt) in ((F(0),F(0)),(F(1,2),F(0))):
            C=rows(dn,dt)
            Cm=mp.matrix(len(C),nX)
            for i,row in enumerate(C):
                nrm=mp.sqrt(sum((mp.mpf(x.numerator)/mp.mpf(x.denominator))**2 for x in row))
                for j,x in enumerate(row): Cm[i,j]=mp.mpf(x.numerator)/mp.mpf(x.denominator)/nrm
            CZ=Cm*Zm_*V
            drop=[i for i in range(k) if i not in keep]
            cz_drop=max([abs(CZ[a,i]) for a in range(CZ.rows) for i in drop]+[mp.mpf(0)])
            A=mp.matrix(CZ.rows,len(keep))
            for jj,i in enumerate(keep):
                for a in range(CZ.rows): A[a,jj]=CZ[a,i]/mp.sqrt(w[i])
            sv=mp.svd_r(A,compute_uv=False)
            svl=sorted([sv[i] for i in range(len(sv))],reverse=True)
            print("  r=%g (%s,%s) 落とした方向での C の最大=%s σ："%(r,dn,dt,mp.nstr(cz_drop,3)),[mp.nstr(x,4) for x in svl],flush=True)
    print("done %.0fs"%(time.time()-t0))
if os.environ.get('FULL')=='1': main_full()
