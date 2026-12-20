# B その 173 ①：(a) Σd_i²/m_i ≤ ‖f−Pf‖²_ρ・(b) E_min(p)=½pᵀ(CG⁻¹Cᵀ)†p を、ノート 179 の空間（CCD の jet の節点の基底ψ＋界面関数 χ）の S3 の 1 段（厳密な特性線の移流＋ρ_{n+1}-L² 射影・N=32・2 界面・r=1e3・CFL 0.4：界面 X が節点 8 を越える）で測る。
import numpy as np, sys, io, contextlib, os
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    from s190_exception12_1d import Space
from numpy.polynomial.legendre import leggauss
G8,W8=leggauss(8)
N=32; r=1e3; delta=0.4; m=3
X0,Y0=7.8,0.726*N          # n 段の界面（X は +δ で節点 8 を越える）
sp=Space(N)
def rho_fun(x,X,Y): 
    xm=x%N; return r if (X%N<=xm<Y%N) else 1.0
def basis(x,X,Y):
    """基底の値：[ψ_0..ψ_{N−1}, χ_k(X)(k=1..m), χ_k(Y)]"""
    v=list(sp.psi(x))
    for s in (X,Y):
        for k in range(1,m+1): v.append(sp.chi(x,s,k))
    return np.array(v)
def pieces(cuts):
    pts=[];wts=[];mids=[]
    cuts=sorted(set(c%N if c>=N or c<0 else c for c in cuts)); cuts=cuts+[cuts[0]+N]
    for lo,hi in zip(cuts[:-1],cuts[1:]):
        if hi-lo<1e-13: continue
        mid=0.5*(lo+hi)
        for g,w in zip(G8,W8): pts.append(0.5*(hi-lo)*g+mid); wts.append(0.5*(hi-lo)*w); mids.append(mid)
    return np.array(pts),np.array(wts),np.array(mids)
# --- n 段：場 u_h^n ∈ V_n（折れのある目標の ρ_n-L² 射影）
KW=int(os.environ.get('KW','1'))
f0=lambda x:1+0.5*np.sin(2*np.pi*KW*x/N)+0.25*np.cos(4*np.pi*KW*x/N)
target=lambda x:f0(x)+5.0*sp.bfun(x,X0,1)+2.0*sp.bfun(x,Y0,2)
cutsn=list(range(N))+[X0,Y0]
pn,wn,mn=pieces(cutsn); Vn=np.array([basis(x,X0,Y0) for x in pn]); rn=np.array([rho_fun(mm,X0,Y0) for mm in mn])
Wn=np.sqrt(wn*rn); cn=np.linalg.lstsq(Vn*Wn[:,None],np.array([target(x) for x in pn])*Wn,rcond=1e-14)[0]
un=lambda x: basis(x%N,X0,Y0) @ cn
# --- n+1 段：界面 X1=X0+δ・Y1=Y0+δ・f=T u^n=u_h^n(x−δ)（厳密な移流）
X1,Y1=X0+delta,Y0+delta
cuts=list(range(N))+[(j+0.5) for j in range(N)]+[(j+delta) % N for j in range(N)]+[X1,Y1]
p1,w1,m1=pieces(cuts); V1=np.array([basis(x,X1,Y1) for x in p1]); r1=np.array([rho_fun(mm,X1,Y1) for mm in m1])
fq=np.array([un(x-delta) for x in p1]); W1=np.sqrt(w1*r1)
c1=np.linalg.lstsq(V1*W1[:,None],fq*W1,rcond=1e-14)[0]; Pf=V1 @ c1
G=(V1*(w1*r1)[:,None]).T @ V1
# --- セル K_i=[x_i−½,x_i+½]：m_i・d_i・C
idx=np.floor(p1+0.5).astype(int)%N
mi=np.array([np.sum(w1[idx==i]*r1[idx==i]) for i in range(N)])
d=np.array([np.sum((w1*r1*(fq-Pf))[idx==i]) for i in range(N)])
loss=np.sum(w1*r1*(fq-Pf)**2); Ebef=0.5*np.sum(w1*r1*fq**2); Eaft=0.5*c1 @ G @ c1
lhs=np.sum(d**2/mi)
print("波数 KW=%d（f0=1+½sin(2πKx/N)+¼cos(4πKx/N)・一番細かい波長 N/(2K)=%.1f セル）"%(KW,N/(2*KW)))
print("N=%d r=%g δ=%.2f（X: %.3f→%.3f が節点 8 を越える）・基底の数 %d（節点 %d＋界面関数 %d）"%(N,r,delta,X0,X1,V1.shape[1],N,2*m))
print("(a) Σd_i²/m_i=%.4e・‖f−Pf‖²_ρ=%.4e・比=%.4f（≤1）｜射影の損失 E_before−E_after=%.4e（=½‖f−Pf‖²_ρ=%.4e：相対 %.2e）"%(lhs,loss,lhs/loss,Ebef-Eaft,0.5*loss,0.5*loss/Ebef))
print("    最大の d_i²/m_i を持つセル：%s（セルの数 %d・d の最大 |d_i|=%.3e）"%(np.argsort(-d**2/mi)[:5],N,np.abs(d).max()))
# (b)：C_{iα}=∫_{K_i}ρψ_α・p_i=∫_{K_i}ρ f（幾何の輸送の中間のセルの運動量）
C=np.array([[np.sum((w1*r1*V1[:,a])[idx==i]) for a in range(V1.shape[1])] for i in range(N)]); p=np.array([np.sum((w1*r1*fq)[idx==i]) for i in range(N)])
sv=np.linalg.svd(C,compute_uv=False); rank=np.sum(sv>1e-12*sv[0])
res=np.linalg.norm(C @ c1-p)/np.linalg.norm(p)
CGC=C @ np.linalg.solve(G,C.T)
w,U=np.linalg.eigh(0.5*(CGC+CGC.T)); wmax=w.max(); keep=w>1e-12*wmax
Emin=0.5*(p @ (U[:,keep]/w[keep]) @ (U[:,keep].T @ p))
inrange=np.linalg.norm(p-U[:,keep] @ (U[:,keep].T @ p))/np.linalg.norm(p)
print("(b) C（%d×%d）の階数 %d・特異値の最大 %.3e・最小 %.3e｜p∈range(C)：残差 %.1e（階数が N なら常に可）"%(C.shape[0],C.shape[1],rank,sv[0],sv[-1],inrange))
print("    E_min(p)=%.6e・E_before=%.6e・E_min/E_before=%.6f・E_after（射影 Pf）=%.6e・E_min/E_after=%.6f｜射影後の運動量のずれ ‖Cc1−p‖/‖p‖=%.3e"%(Emin,Ebef,Emin/Ebef,Eaft,Emin/Eaft,res))
print("    比較：(A) を保ちつつエネルギーが増えない関数が在る ⇔ p∈range(C) かつ E_min(p)≤E_before：%s"%("成る" if (inrange<1e-10 and Emin<=Ebef) else "成らない"))
# 107 5.6 の特別な場合（正方で可逆）との照合：W=G^{-1/2} で正規直交化して Q=C G^{-1/2}（N×(N+6)）：1/σ_min(Q)² が最悪の増幅（運動量→エネルギー）
Gs=np.linalg.cholesky(G)   # G=LLᵀ・正規直交基底 c'=Lᵀc ⇒ Q=C L^{-T}
Q=np.linalg.solve(Gs,C.T).T
sq=np.linalg.svd(Q,compute_uv=False); print("    107 の 5.6 の Q（=C Gs^{-T}・N×(N+6)）の特異値：最大 %.4e・最小 %.4e（正方でない：1/σ_min(Q)²=%.3e＝最悪の増幅 E_min(p)/(½‖p‖²_{M⁻¹}) に当たる）"%(sq[0],sq[-1],1/sq[-1]**2))
Mi=np.diag(1/mi); print("    p を質量で正規化した E_min(p)/(½Σp_i²/m_i)=%.4f（107 の 5.6 の最悪の増幅 1/σ_min² の範囲）"%(Emin/(0.5*np.sum(p**2/mi))))
