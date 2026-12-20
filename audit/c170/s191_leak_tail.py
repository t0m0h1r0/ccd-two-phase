# (d) ノート 95 の (L-a)：λ_max(M^{-1/2}GM^{-1/2})≥G_jj/m_j≥(r/h)∫_{Ω_H}|φ_j|²dx。軽い相の自由度 j の基底の重い相への漏れ ℓ_j=(1/h)∫_H|φ_j|²（ρ=1 の重みで）・r·ℓ_j。F13：裾＝軽い相の端の自由度の基底の値を、界面から 1・3・5 セルの重い側の点で。
import numpy as np, sys
sys.path.insert(0,'.')
from s190_exception12_1d import build, Space
N=32
for name,X,Y in (("一般 X=0.237N",0.237*N,0.726*N),("一致 X=8",8.0,24.0),("一致−1e-7",8.0-1e-7,24.0+1e-7)):
    sp,pts,wts,rho,Psi,C,M,G1,G2,hv=build(N,X,Y,1.0,3)     # 基底の値と求積（r は後で掛ける：ρ=1 の重みで漏れを測る）
    PsiT=Psi@sp.Q                                   # φ̃_i（局所基底）の値
    heavy=(hv==1)
    jl=int(np.floor(X-1e-9))                          # 軽い側の界面に最も近い節点（x_j<X）
    print("== %s：軽い側の端の節点 j=%d（X=%.4f）"%(name,jl,X))
    for lab,B in (("節点の基底 ψ_j",Psi),("局所基底 φ̃_j",PsiT)):
        row=[]
        for dj in (0,1,2,3):
            j=jl-dj; leak=np.sum(wts[heavy]*B[heavy,j]**2); row.append("j=%d：ℓ=%.3e"%(j,leak))
        print("   %s の漏れ ℓ_j=(1/h)∫_H|·|²：%s"%(lab,"・".join(row)))
        j=jl; lk=np.sum(wts[heavy]*B[heavy,j]**2); print("      r·ℓ（j=%d）：r=1e3：%.3e・1e6：%.3e（(L-a) の下界の大きさ）"%(j,1e3*lk,1e6*lk))
    # 裾：重い側の点 x=X+d（d=1,3,5 セル）での値の絶対値の最大（その点の周りの 1 セルで）
    def tail(Bcol,d):
        m=(pts>=X+d-0.5)&(pts<=X+d+0.5)&heavy; return np.abs(Bcol[m]).max() if m.any() else np.nan
    for lab,B,j in (("ψ_j（j=%d）"%jl,Psi,jl),("φ̃_j（j=%d）"%jl,PsiT,jl),("χ₁（界面 X）",C,0),("χ₂（界面 X）",C,1),("χ₃（界面 X）",C,2)):
        print("   裾 %s：界面から 1・3・5 セルの重い側の最大 |値|：%.3e・%.3e・%.3e"%(lab,tail(B[:,j],1),tail(B[:,j],3),tail(B[:,j],5)))
