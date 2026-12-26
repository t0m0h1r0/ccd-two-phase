import numpy as np
from s249_pair_form import phi
Wd=10;ng=16
S=lambda i,x:phi(x-i);dS=lambda i,x:phi(x-i,1)
Tk=['c']+list(range(-3,Wd+3))
T=lambda k,x:(np.ones_like(x) if k=='c' else dS(k,x))
xs=(np.arange(Wd*ng)+.5)/ng;X,Y=np.meshgrid(xs,xs,indexing='ij');w=1.0/ng**2
def run(mask,label,seed=0):
    idx=[(i,k) for i in range(-3,Wd+3) for k in Tk]
    cols=np.array([(S(i,X)*T(k,Y))[mask] for (i,k) in idx]).T
    rng=np.random.default_rng(seed)
    # R_h：滑らかな乱数の場から V（相の上の L² 射影）を引く＝全ての W_D と直交（Galerkin の式）
    R0=sum(rng.standard_normal()*np.cos(a*X+b*Y+c) for a,b,c in rng.uniform(0.3,2.5,(12,3)))
    r0=R0[mask]
    c,*_=np.linalg.lstsq(cols*np.sqrt(w),r0*np.sqrt(w),rcond=1e-12)
    Rh=r0-cols @ c
    gal=np.abs(cols.T @ Rh*w).max()
    # 成分ごとの和：相の成分 1（x<3.2）・2（x>4.3）
    return cols,Rh,gal,idx
for label,mask in (("単一の連結（相＝全域・縞なし）",np.ones_like(X,bool)),("縞 β（3.2<x<4.3 の幅 1.1 セル）で相が 2 成分",(X<3.2)|(X>4.3))):
    cols,Rh,gal,idx=run(mask,label)
    comp1=(X<3.2)[mask];comp2=(X>4.3)[mask]
    r1=cols.T @ (Rh*comp1)*w;r2=cols.T @ (Rh*comp2)*w
    sel=[n for n,(i,k) in enumerate(idx) if 2<=i<=5 and k in (2,3,4,5)]   # 縞の近くに台のある W_D
    print(label,"：Galerkin の式の残り max|∫W_D R_h|=%.1e"%gal)
    print("   W_D（縞の近く 16 本）の r¹_D（成分 1）の絶対値の最大 %.3e・中央値 %.3e／和 r¹+r² の最大 %.1e／|r¹|/max|W_D の台の ∫|R_h|W_D| の比の最大 %.2f"%(np.abs(r1[sel]).max(),np.median(np.abs(r1[sel])),np.abs((r1+r2)[sel]).max(),(np.abs(r1[sel])/np.maximum(np.abs(cols[:,sel]*Rh[:,None]).sum(0)*w,1e-30)).max()))
