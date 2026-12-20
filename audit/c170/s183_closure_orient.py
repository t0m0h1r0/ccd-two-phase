# 順 3：跳びの補正の閉じ方の直し（r_m<1 の階は反対側の延長で閉じる）。T の固有値・最小特異値・(I+DT)⁻¹ のノルム。方式：CCD（ライブラリの内部の 2 行・係数そのまま）＋五次エルミート。
import numpy as np, sys
sys.path.insert(0,'.')
from math import factorial
import s172_closure_alpha as S
from s172_closure_alpha import window_jets, herm_coef, deriv_at, build_AB, ratios, bernpoly
from s165_known_jump import C_direct_window
def Tleft(alpha,mmax,M=40):
    """左のランプ g̃_m=(x−s)^m/m!·H(s−x) に plain な CCD＋五次エルミートで m' 階微分（行 0..mmax）"""
    js=np.arange(-M,M+1).astype(float); T=np.zeros((mmax+1,mmax)); i0=M
    for m in range(1,mmax+1):
        d=js-alpha; Hl=(d<0).astype(float)
        g=Hl*d**m/factorial(m); z1=Hl*d**(m-1)/factorial(m-1); z2=Hl*(d**(m-2)/factorial(m-2) if m>=2 else 0*d)
        Z1,Z2=window_jets(g,z1,z2,M); c=herm_coef(g[i0],Z1[i0],Z2[i0],g[i0+1],Z1[i0+1],Z2[i0+1])
        for mp in range(0,mmax+1): T[mp,m-1]=deriv_at(c,alpha,mp)
    return T
if __name__=='__main__':
    for mmax in (3,5):
        print("mmax=%d：T（右のランプ）・T^L（左のランプ）の固有値・最小特異値（α 走査 0.02〜0.98）"%mmax)
        emin=1e9;emax=-1e9;smin=1e9;lmin=1e9;lmax=-1e9;imag=0
        for a in np.linspace(0.02,0.98,25):
            T=S.Tcached(a,mmax)[1:]; TL=Tleft(a,mmax)[1:]
            for (X,nm) in ((T,'T'),(TL,'TL')):
                ev=np.linalg.eigvals(X); imag=max(imag,np.abs(ev.imag).max())
                if nm=='T': emin=min(emin,ev.real.min()); emax=max(emax,ev.real.max()); smin=min(smin,np.linalg.svd(X,compute_uv=False).min())
                else: lmin=min(lmin,ev.real.min()); lmax=max(lmax,ev.real.max())
        print("  T：固有値の実部の範囲 [%.3e, %.6f]・T^L：[%.3e, %.6f]・max|Im|=%.1e・T の最小特異値の最小 %.2e"%(emin,emax,lmin,lmax,imag,smin))
        a=0.5; print("   α=0.5：T=\n",np.array2string(S.Tcached(a,mmax)[1:],precision=4,suppress_small=True)); print("   T^L=\n",np.array2string(Tleft(a,mmax)[1:],precision=4,suppress_small=True))
