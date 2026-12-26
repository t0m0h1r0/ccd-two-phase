# C：B 7880933761（A と別の実装）：D の M2（#482 7880596995）の κ=0 ブロックの圧力の核を独立に。N=32・h=1・周期・Γ1:y=x+c1(c1=θ)・Γ2:y=x+c2(c2=θ+16)・乗数 μ_m(s)=φ̃_0(s−m−δ)・s=x+y。
import sys,io,contextlib,itertools
sys.path.insert(0,'.')
from fractions import Fraction as F
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
E.N=64
P=(1<<61)-1
import os
N=int(os.environ.get('NN','32'))
# ---- 1 次元の局所基底（厳密）：φ̃_0 のセル c∈[−3,2] の多項式 P0[c]（t=x−c）・τ_j=(Σ_{i≥j}φ̃_i)′
P0={c:E.phi_cell(0,c%64) for c in range(-3,3)}
def dpol(p): return [k*p[k] for k in range(1,len(p))] or [F(0)]
def padd(a,b):
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else F(0))+(b[i] if i<len(b) else F(0)) for i in range(n)]
dP0={c:dpol(p) for c,p in P0.items()}
def phi_cell0(c): return P0.get(c,[F(0)])          # φ̃_0 のセル c の多項式
def tau_cell(j,c):
    """τ_j のセル c（t=x−c）の多項式：Σ_{i≥j}(φ̃_i)′ ＝ Σ_{i≥j, c−i∈[−3,2]} dP0[c−i]"""
    out=[F(0)]
    for i in range(c-2,c+4):
        if i>=j and (c-i) in dP0: out=padd(out,dP0[c-i])
    return out
def compose(p,alpha,beta):
    """p(αx+β) を x の多項式に"""
    res=[F(0)]; powr=[F(1)]
    for k,co in enumerate(p):
        res=padd(res,[co*v for v in powr])
        powr=E.pmul(powr,[beta,alpha])
    return res
# ---- 基底：型 u: φ̃(x)τ_d(y)・v: τ_0(x)φ̃_d(y)・p: τ_0(x)τ_d(y)（原点の基底 n=0）。d は y の添字
def cellpoly_x(typ,cx):   # x 方向の因子（添字 0）
    return phi_cell0(cx) if typ in ('u',) else tau_cell(0,cx)
def cellpoly_y(typ,d,cy):
    return tau_cell(d,cy) if typ in ('u','p') else phi_cell0(cy-d)
def supp_x(typ): return range(-3,3) if typ=='u' else range(-3,2)
def supp_y(typ,d): return range(d-3,d+2) if typ in ('u','p') else range(d-3,d+3)
def nz(p): return any(v!=0 for v in p)
# ---- 幾何
import os
theta=F(os.environ.get('TH','1/2'))
c1=theta; c2=theta+N//2
def phase_cells(typ,d):
    """基底の台のセル (cx,cy) のオフセット j=cy−cx の集合（多項式が非零のセルだけ）"""
    js=set()
    for cx in supp_x(typ):
        if not nz(cellpoly_x(typ,cx)): continue
        for cy in supp_y(typ,d):
            if nz(cellpoly_y(typ,d,cy)): js.add(cy-cx)
    return js
def in_L(j):    # セル（y−x∈[j−1,j+1]）が軽い相 (c1,c2) と正の測度で交わるか（mod N）
    for sh in (-N,0,N):
        if (j+1+sh)>c1 and (j-1+sh)<c2: return True
    return False
def in_H(j):
    # 重い相：y−x∈(c2,c1+N)（mod N）
    for sh in (-N,0,N):
        if (j+1+sh)>c2 and (j-1+sh)<c1+N: return True
    return False
def dofs(typ):
    out=[]
    for d in range(N):
        js=phase_cells(typ,d)
        L=any(in_L(j) for j in js); H=any(in_H(j) for j in js)
        if L: out.append((d,'L'))
        if H: out.append((d,'H'))
    return out
DU=dofs('u'); DV=dofs('v'); DP=dofs('p')
print("次元（D：Q=N+20=52・u,v=N+22=54）：Q=%d u=%d v=%d"%(len(DP),len(DU),len(DV)),flush=True)
# ---- 乗数の和 M_p(s)=Σ_{m≡p(2)} φ̃_0(s−m−δ) のセル多項式（変数 t=s−δ−cs）
def M_cell(p,cs):
    out=[F(0)]
    for m in range(cs-3,cs+4):
        if m%2==p and (cs-m) in P0: out=padd(out,P0[cs-m])
    return out
def I_row(typ,d,iface,pcls,delta):
    """∫ M_p(s−δ)·ψ_{0,d}(x,x+c') dx（線 y=x+c'・c'=c_i+kN）"""
    ci=c1 if iface==1 else c2
    best=None
    for k in (-1,0,1):
        cp=ci+k*N
        if abs(d-cp)<=6.6: best=cp
    if best is None: return F(0)
    cp=best
    bps=set(F(q,4) for q in range(-12,13))
    for m in range(-40,41):
        for v in (F(m)-cp, (F(m)-cp+delta)/2, F(m), (F(m)-cp)/2):
            if -3<=v<=3: bps.add(v)
    xs=sorted(bps); tot=F(0)
    for x0,x1 in zip(xs[:-1],xs[1:]):
        xm=(x0+x1)/2
        cx=int(xm//1); ymid=xm+cp; cy=int(ymid//1)
        pa=cellpoly_x(typ,cx); pb=cellpoly_y(typ,d,cy)
        if not (nz(pa) and nz(pb)): continue
        sm=2*xm+cp-delta; cs=int(sm//1)
        pm=M_cell(pcls,cs)
        if not nz(pm): continue
        A=compose(pa,F(1),F(-cx)); B=compose(pb,F(1),cp-cy); Mx=compose(pm,F(2),cp-delta-cs)
        prod=E.pmul(E.pmul(A,B),Mx)
        tot+=E.integrate(prod,x0,x1)
    return tot
def modp(x): return float(x)
def rank_mod(M):
    M=[r[:] for r in M]; rk=0; ncol=len(M[0]) if M else 0
    for c in range(ncol):
        piv=None
        for r in range(rk,len(M)):
            if M[r][c]%P: piv=r;break
        if piv is None: continue
        M[rk],M[piv]=M[piv],M[rk]
        inv=pow(M[rk][c],P-2,P); M[rk]=[x*inv%P for x in M[rk]]
        for r in range(len(M)):
            if r!=rk and M[r][c]%P:
                f=M[r][c]; M[r]=[(x-f*y)%P for x,y in zip(M[r],M[rk])]
        rk+=1
    return rk
# ---- B（強い発散の係数表現）：u(d,α)→q(d,α)−q(d−1,α)・v(d,α)→q(d,α)−q(d+1,α)
qidx={dofa:i for i,dofa in enumerate(DP)}
X=[('u',)+a for a in DU]+[('v',)+a for a in DV]
Bm=[[0]*len(X) for _ in DP]
for jx,(typ,d,al) in enumerate(X):
    if (d%N,al) in qidx: Bm[qidx[(d%N,al)]][jx]=(Bm[qidx[(d%N,al)]][jx]+1)%P
    else: print('q 無し(+)',typ,d,al,flush=True)
    d2=(d-1)%N if typ=='u' else (d+1)%N
    if (d2,al) in qidx: Bm[qidx[(d2,al)]][jx]=(Bm[qidx[(d2,al)]][jx]-1)%P
    else: print('q 無し(-)',typ,d2,al,flush=True)
def rows(dn,dt):
    R=[]
    for iface in (1,2):
        for kind in ('n','t'):
            for pc in (0,1):
                row=[]
                for (typ,d,al) in X:
                    delta=dn if kind=='n' else dt
                    I=I_row(typ,d,iface,pc,delta)
                    sg=1 if al=='L' else -1
                    comp=(-1 if typ=='u' else 1) if kind=='n' else 1
                    row.append(modp(I*sg*comp))
                R.append(row)
    return R
import sys

import numpy as np
from numpy.polynomial import polynomial as NP
_fc={}
def fl(p): return np.array([float(v) for v in p])
def fx(typ,cx):
    k=('x',typ,cx)
    if k not in _fc: _fc[k]=fl(cellpoly_x(typ,cx))
    return _fc[k]
def fy(typ,d,cy):
    k=('y',typ,d,cy)
    if k not in _fc: _fc[k]=fl(cellpoly_y(typ,d,cy))
    return _fc[k]
GX,GW=np.polynomial.legendre.leggauss(8)
def region_int(PA,PB,cx,cy,lo,hi):
    """∫∫ PA(x-cx)PB(y-cy) over cell [cx,cx+1]x[cy,cy+1] ∩ {lo<y-x<hi}（lo,hi は float）"""
    G=NP.polyint(PB)
    bps=sorted(set([float(cx),float(cx+1)]+[v for v in (cy-lo,cy+1-lo,cy-hi,cy+1-hi) if cx<v<cx+1]))
    tot=0.0
    for a,b in zip(bps[:-1],bps[1:]):
        xm=(a+b)/2
        yl=max(cy,xm+lo); yh=min(cy+1,xm+hi)
        if yh<=yl: continue
        xs=(b-a)/2*GX+(a+b)/2; w=(b-a)/2*GW
        yl_=np.maximum(cy,xs+lo)-cy; yh_=np.minimum(cy+1,xs+hi)-cy
        inner=NP.polyval(yh_,G)-NP.polyval(yl_,G)
        tot+=np.sum(w*NP.polyval(xs-cx,PA)*inner)
    return tot
th=float(theta)
strips={'L':[(th+k*N,th+N//2+k*N) for k in (-1,0,1)],'H':[(th+N//2+k*N,th+(k+1)*N) for k in (-1,0,1)]}
def mass_entry(typ,di,dj,al):
    tot=0.0
    for m in (-1,0,1):
        dj_=dj+m*N
        if abs(dj_-di)>9: continue
        for n in range(-8,9):
            for cx in supp_x(typ):
                pai=fx(typ,cx); paj=fx(typ,cx-n)
                if not (pai.any() and paj.any()): continue
                PA=NP.polymul(pai,paj)
                for cy in supp_y(typ,di):
                    pbi=fy(typ,di,cy); pbj=fy(typ,dj_,cy-n)
                    if not (pbi.any() and pbj.any()): continue
                    PB=NP.polymul(pbi,pbj)
                    for (lo,hi) in strips[al]:
                        if cy+1-cx<=lo or cy-cx-1>=hi: continue
                        tot+=region_int(PA,PB,cx,cy,lo,hi)
    return tot
nX=len(X)
M0=np.zeros((nX,nX))
for a,(ta,da,aa) in enumerate(X):
    for b,(tb,db,ab) in enumerate(X):
        if b<a or ta!=tb or aa!=ab: continue
        v=mass_entry(ta,da,db,aa); M0[a,b]=v; M0[b,a]=v
np.save('s246g8_M0_N%d_th%s.npy'%(N,os.environ.get('TH','1/2').replace('/','_')),M0)
print("N=%d theta=%s：M0 対称差=%.2e 最小固有値=%.3e 最大=%.3e"%(N,theta,abs(M0-M0.T).max(),np.linalg.eigvalsh(M0).min(),np.linalg.eigvalsh(M0).max()),flush=True)
Bf=np.zeros((len(DP),nX))
for jx,(typ,d,al) in enumerate(X):
    if (d%N,al) in qidx: Bf[qidx[(d%N,al)],jx]+=1
    d2=(d-1)%N if typ=='u' else (d+1)%N
    if (d2,al) in qidx: Bf[qidx[(d2,al)],jx]-=1
u_,sv,vt=np.linalg.svd(Bf); rk=int((sv>1e-10).sum()); Z=vt[rk:].T
isH=np.array([al=='H' for (t,d,al) in X])
uni=np.array([1.0 if t=='u' else 0.0 for (t,d,al) in X])
for r in (1.0,1e6):
    sc=np.where(isH,r,1.0); M=M0*sc[:,None]*0+M0*np.where(isH,r,1.0)[:,None]   # ρ は H の行・列（同じ相どうしだけ非零）に r
    print("  r=%g 道具の行：uᵀMu=%.6g（既知 (c2−c1)(1+r)=%.6g）・M 最小固有値=%.3e"%(r,uni @ M@uni,(N/2)*(1+r),np.linalg.eigvalsh(M).min()),flush=True)
    Gm=Z.T @ M@Z; w,V=np.linalg.eigh(Gm); keep=w>1e-12*w.max()
    print("  r=%g Z の次元 %d・M で零（関数として 0）の方向 %d・G の最小の残す固有値 %.3e・最大 %.3e"%(r,Z.shape[1],int((~keep).sum()),w[keep].min(),w.max()),flush=True)
    Zm=Z @ V[:,keep]/np.sqrt(w[keep])
    Cn_=np.array(rows(F(0),F(0))); null_chk=np.abs(Cn_ @ (Z @ V[:,~keep])).max() if (~keep).any() else 0.0
    print("  r=%g 零の方向での C の値の最大（0 のはず）=%.2e"%(r,null_chk),flush=True)
    for (dn,dt) in ((F(0),F(0)),(F(1,2),F(0))):
        C=np.array(rows(dn,dt)); C=C/np.linalg.norm(C,axis=1,keepdims=True).clip(1e-300)
        s2=np.linalg.svd(C @ Zm,compute_uv=False)
        print("  r=%g (%s,%s) σ(M 正規化)："%(r,dn,dt),["%.3e"%v for v in s2],flush=True)
print("done")
