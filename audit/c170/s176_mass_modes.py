# 保存の確かめ（滑らかな低い固有モード）：非零固有値のモード u で、質量 𝓜(u) の変化率 cᵀRu＝λ cᵀu は 0 でなければならない（連続では ∫ρu=0）。|cᵀu|/(Σρ|u|) を節点の和 ρᵀu と、Euler–Maclaurin 補正つき c で比べる。
import numpy as np,sys
sys.path.insert(0,'.')
from s172_closure_alpha import operators_alpha
for mmax in (3,5):
  for (rB,mB) in ((2.,3.),(10.,10.),(1.,100.)):
    for N in (32,64,128):
        rho,K,mu,cv=operators_alpha(N,N//4,0.3,3*N//4,0.6,rB,mB,mmax); R=K/rho[:,None]
        w,V=np.linalg.eig(R); idx=np.argsort(-w.real); idx=[i for i in idx if abs(w[i])>1][:3]
        s=[]
        for i in idx:
            u=V[:,i].real if abs(w[i].imag)<1e-6*abs(w[i]) else V[:,i]
            u=u/np.abs(u).max(); d=np.sum(rho*np.abs(u))
            s.append("λ=%.1f 節点 %.1e セル %.1e"%(w[i].real,abs(rho@u)/d,abs(cv@u)/d))
        print("mmax=%d (ρ_B,μ_B)=(%g,%g) N=%d：%s"%(mmax,rB,mB,N," | ".join(s)))
