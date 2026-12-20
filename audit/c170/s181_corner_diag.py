# P0-c：極端な隅の正の固有値の原因（補正を足さない・記号と小さい行列）。(I+DT) の条件数・r_m の大きさ・正の固有値の固有ベクトルの局在。
import numpy as np, sys
sys.path.insert(0,'.')
import s172_closure_alpha as S
def info(N,th1,th2,rB,mB,mmax):
    h=1/N;k1=N//4;k2=3*N//4
    rho,K,mu,cv=S.operators_alpha(N,k1,th1,k2,th2,rB,mB,mmax); R=K/rho[:,None]; w,V=np.linalg.eig(R)
    i=np.argmax(w.real); v=V[:,i]; a=np.abs(v)/np.abs(v).max()
    print("N=%d θ=(%.3f,%.3f) ρ_B=%g μ_B=%g mmax=%d：max Re/|λ|max=%.2e（λ=%.3e%+.3ei）"%(N,th1,th2,rB,mB,mmax,w.real.max()/np.abs(w).max(),w[i].real,w[i].imag))
    for (kk,th,mm,mp,rm,rp,name) in ((k1,th1,1.0,mB,1.0,rB,"界面 1"),(k2,th2,mB,1.0,rB,1.0,"界面 2")):
        T=S.Tcached(th,mmax)[1:]; rr=S.ratios(rm,mm,rp,mp,mmax); D=np.diag(rr-1.0); Mx=np.eye(mmax)+D@T
        print("   %s：r_m=%s・cond(I+DT)=%.2e・最小特異値=%.2e"%(name,np.array2string(rr,precision=2),np.linalg.cond(Mx),np.linalg.svd(Mx,compute_uv=False).min()))
    near=[(j,round(float(a[j]),2)) for j in np.argsort(-a)[:6]]
    print("   正の固有モードの大きい節点（節点番号・|v|/max）：",near,"（界面は節点 %d・%d の付近）"%(k1,k2))
info(32,0.085,0.461,703.0,1.84e-3,3)
info(64,0.085,0.461,703.0,1.84e-3,3)
info(32,0.1,0.9,1e-3,1e3,5)
info(32,0.1,0.1,1.0,1e-3,3)     # 81 組の最悪（丸め）の参照
