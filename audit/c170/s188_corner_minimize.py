# 順 3'：mmax=3 の隅の反例の最小化（1 つずつ動かす）と正のモードの形。方式：CCD（ライブラリの内部 2 行）の (α) 閉じ方。N=32。
import numpy as np, sys
sys.path.insert(0,'.')
import s172_closure_alpha as S
N=32;k1=8;k2=24
base=dict(th1=0.085,th2=0.461,rB=703.0,mB=1.84e-3)
def rel(th1,th2,rB,mB):
    rho,K,mu,cv=S.operators_alpha(N,k1,th1,k2,th2,rB,mB,3); R=K/rho[:,None]; w=np.linalg.eigvals(R); return w.real.max()/np.abs(w).max()
print("基準の隅：%.3e"%rel(**base))
print("1 つずつ動かす（他は隅の値）：max Re/|λ|max")
for key,vals in (("rB",[1,3,10,30,100,300,703,1e3,3e3,1e4]),("mB",[1,1e-1,1e-2,3e-3,1.84e-3,1e-3,3e-4,1e-4,1e-5]),("th1",[0.02,0.085,0.2,0.4,0.6,0.8,0.98]),("th2",[0.02,0.1,0.3,0.461,0.7,0.9,0.98])):
    out=[]
    for v in vals:
        b=dict(base); b[key]=v; out.append("%g:%.1e"%(v,rel(**b)))
    print("  %s：%s"%(key," ".join(out)))
# 比（ρ/μ）だけで決まるか：ρ_B と μ_B を同じ倍率で動かす
print("ρ_B/μ_B=3.8e5 を固定して (ρ_B,μ_B) を同時に動かす：",end="")
for s in (1e-3,1e-2,1e-1,1,10):
    print("(%g,%g):%.1e"%(703*s,1.84e-3*s,rel(0.085,0.461,703*s,1.84e-3*s)),end=" ")
print()
# 正のモードの形と diag ρ の計量での対称部分
rho,K,mu,cv=S.operators_alpha(N,k1,0.085,k2,0.461,703.0,1.84e-3,3); R=K/rho[:,None]; w,V=np.linalg.eig(R); i=np.argmax(w.real); v=V[:,i].real; v/=np.abs(v).max()
print("正の固有値 λ=%.4e（|λ|max=%.3e）・固有ベクトル（節点 0..31）の符号の変化数 %d・定数との内積 cos=%.4f"%(w[i].real,np.abs(w).max(),int((np.diff(np.sign(v))!=0).sum()),abs(v.sum())/np.linalg.norm(v)/np.sqrt(N)))
print("  v の範囲：軽い側（節点 0..7・25..31）の平均 %.3f・重い側（9..24）の平均 %.3f・最大の振幅の節点 %d"%(v[list(range(0,8))+list(range(25,32))].mean(),v[9:25].mean(),np.argmax(np.abs(v))))
W=np.diag(rho); Ssym=0.5*(W@R+(W@R).T); ws,Vs=np.linalg.eigh(Ssym); print("  diag ρ の計量の対称部分 (WR+(WR)ᵀ)/2：最大固有値 %.3e（‖WR‖₂=%.3e：比 %.2e）・正の固有値の個数 %d"%(ws[-1],np.linalg.norm(W@R,2),ws[-1]/np.linalg.norm(W@R,2),(ws>1e-9*abs(ws).max()).sum()))
vs=Vs[:,-1]; vs/=np.abs(vs).max(); print("  最大の対称部分の固有ベクトルと正のモードの cos=%.4f"%(abs(vs@v)/np.linalg.norm(vs)/np.linalg.norm(v)))
# 自己随伴性の欠け：‖WR−(WR)ᵀ‖/‖WR‖
print("  非対称の度合い ‖WR−(WR)ᵀ‖₂/‖WR‖₂ = %.3e"%(np.linalg.norm(W@R-(W@R).T,2)/np.linalg.norm(W@R,2)))
