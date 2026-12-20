# P0-a：ガレルキン形（試験＝試行）の内部の修正波数。一様な周期の格子・CCD の jet（ライブラリの内部の 2 行）から五次エルミート（C²）で再構築・M=ΨᵀGΨ・C=ΨᵀG₁Ψ（G=∫ΦΦᵀ・G₁=∫ΦΦ′ᵀ）。
# 記号：u_j=e^{iκj} に対する M⁻¹C の固有値 λ(κ)（厳密は iκ）を、CCD の A⁻¹B（z¹=iκ_mod）と比べる。方式：CCD の jet からのガレルキン形（CCD の微分の写像そのものではない）。
import numpy as np, sys
sys.path.insert(0,'.')
from s172_closure_alpha import herm_coef
from s168_stage2_diffusion import build_AB
from numpy.polynomial.legendre import leggauss
xg,wg=leggauss(8); xg=0.5*(xg+1); wg=0.5*wg
# 基底 Φ_k(t)（k=0..5：u0,z1_0,z2_0,u1,z1_1,z2_1・h=1・t∈[0,1]）の多項式の係数
Cf=np.array([herm_coef(*np.eye(6)[k]) for k in range(6)])   # Cf[k][p]：Φ_k=Σ_p Cf[k][p] t^p
Pt=np.array([xg**p for p in range(6)]).T; dPt=np.array([p*xg**(p-1) if p else 0*xg for p in range(6)]).T
Phi=np.dot(Pt,Cf.T); dPhi=np.dot(dPt,Cf.T)         # (8,6)
G=np.dot(Phi.T*wg,Phi); G1=np.dot(Phi.T*wg,dPhi)
def build(N):
    A,B=build_AB(N); Z=-np.linalg.solve(A,B); P=np.zeros((3*N,N)); P[0::3]=np.eye(N); P[1::3]=Z[0::2]; P[2::3]=Z[1::2]
    M=np.zeros((N,N)); C=np.zeros((N,N))
    for e in range(N):
        rows=np.concatenate([P[3*e:3*e+3],P[3*((e+1)%N):3*((e+1)%N)+3]])
        M+=np.dot(rows.T,np.dot(G,rows)); C+=np.dot(rows.T,np.dot(G1,rows))
    return M,C,Z
if __name__=='__main__':
    N=128; M,C,Z=build(N)
    j=np.arange(N); print("既知：M 対称 %.1e・C+Cᵀ（周期の境界項なし）%.1e・定数 C·1=%.1e"%(np.abs(M-M.T).max(),np.abs(C+C.T).max(),np.abs(C @ np.ones(N)).max()))
    print("κ=kh：(Galerkin M⁻¹C の虚部−κ)/κ・（CCD の A⁻¹B の虚部−κ）/κ・Galerkin の実部")
    rows=[]
    for n in (1,2,3,4,6,8,12,16,24,32):
        kap=2*np.pi*n/N; v=np.exp(1j*kap*j)
        lam=np.vdot(v,np.linalg.solve(M,C @ v))/np.vdot(v,v); ccd=np.vdot(v,Z[0::2] @ v)/np.vdot(v,v)
        rows.append((kap,lam,ccd)); print("  κ=%.4f：%.3e  %.3e  Re=%.2e"%(kap,(lam.imag-kap)/kap,(ccd.imag-kap)/kap,lam.real))
    k=np.array([r[0] for r in rows]); eg=np.array([abs(r[1].imag-r[0]) for r in rows]); ec=np.array([abs(r[2].imag-r[0]) for r in rows])
    for lab,e in (("Galerkin",eg),("CCD",ec)):
        sl=np.diff(np.log(e[:5]))/np.diff(np.log(k[:5])); print("  %s の誤差の傾き（κ の小さい 5 点の対数微分）："%lab,np.array2string(sl,precision=2))
    print("  κ≤π/2 の最大誤差（|Im λ−κ|/κ）：Galerkin %.2e・CCD %.2e"%(max(abs(r[1].imag-r[0])/r[0] for r in rows if r[0]<=np.pi/2),max(abs(r[2].imag-r[0])/r[0] for r in rows if r[0]<=np.pi/2)))
