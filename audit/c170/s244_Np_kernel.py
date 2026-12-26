# C：B 7881758182 の次：N_p（線分ごとの法線モーメント ∫t^j[w·n]ds, j=0..p）の κ=0 の核。p=0..5。s241 の基底・B・rank を再利用（mod 2^61−1）。
# 開示：本スクリプトを書く前に D 7881620703 の表（p=0,1→3・p=2,3→7・p=4,5→11）を読んでいる＝p=4,5 は既知の答えの行（A の T6 の 11）、p=2,3 は D の式の独立の試験にならない（読んだ後）。
import sys
sys.argv=[sys.argv[0]]
import s241_kappa0_core as S
from fractions import Fraction as F
E=S.E; N=S.N; P=S.P
def seg_row(typ,d,iface,which,j,th):
    ci=S.c1 if iface==1 else S.c2
    best=None
    for k in (-1,0,1):
        if abs(d-(ci+k*N))<=6.6: best=ci+k*N
    if best is None: return F(0)
    cp=best; tot=F(0)
    xs=sorted(set(F(q,4) for q in range(-12,13)))
    for x0,x1 in zip(xs[:-1],xs[1:]):
        xm=(x0+x1)/2
        k=int(xm//1); frac=xm-k
        # セル列 k の 2 線分：a=[k,k+1-θ]・b=[k+1-θ,k+1]
        if frac< 1-th: sa=(k,k+1-th); typ_seg='a'
        else: sa=(k+1-th,k+1); typ_seg='b'
        if typ_seg!=which: continue
        a0,a1=sa
        cx=k; cy=int((xm+cp)//1)
        pa=S.cellpoly_x(typ,cx); pb=S.cellpoly_y(typ,d,cy)
        if not (S.nz(pa) and S.nz(pb)): continue
        A=S.compose(pa,F(1),F(-cx)); Bp=S.compose(pb,F(1),cp-cy)
        T=S.compose([F(0)]*j+[F(1)],1/(a1-a0),-a0/(a1-a0))   # t=(x-a0)/(a1-a0)
        tot+=E.integrate(E.pmul(E.pmul(A,Bp),T),x0,x1)
    return tot
def rows_Np(p,th):
    R=[]
    for iface in (1,2):
        for which in ('a','b'):
            for j in range(p+1):
                row=[]
                for (typ,d,al) in S.X:
                    I=seg_row(typ,d,iface,which,j,th)
                    sg=1 if al=='L' else -1
                    comp=-1 if typ=='u' else 1
                    row.append(S.modp(I*sg*comp))
                R.append(row)
    return R
th=S.theta  # 1/2 → S の c1,c2 と一致
rB=S.rank_mod(S.Bm); dimQ=len(S.DP)
print("θ=%s・rank B=%d・dimQ=%d"%(th,rB,dimQ),flush=True)
for p in range(0,6):
    C=rows_Np(p,th)
    rC=S.rank_mod(C); rBC=S.rank_mod(S.Bm+C)
    print("p=%d：行数 %d・rank C=%d・rank[B;C]=%d・dim ker S=(dimQ+rank C−rank[B;C])=%d・(dimQ−rank(B ker C))=%d"%(p,len(C),rC,rBC,dimQ+rC-rBC,dimQ-(rBC-rC)),flush=True)
print("done")
