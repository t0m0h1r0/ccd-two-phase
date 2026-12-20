# P0-b(2)：P4 挿入のガレルキン形の静止のスペクトル（u̇=−M⁻¹UC u・N 項なし）・σ_min(M)・cond(M)。θ＝界面の点と節点 k の距離/h。
import numpy as np, sys, io, contextlib
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s161_ccd_galerkin_twophase as S
for N in (16,32):
    h=1/N;k=N//4;k2=3*N//4
    for r in (1,1000):
        for th in (0.5,1e-2,1e-4,1e-6):
            geo=S.Geo(N,r,[k*h+th*h,k2*h+0.5*h]); Mm,C,Nm,xs,ids,Psi,rho=S.system(geo,0.0)
            ev=np.linalg.eigvals(np.linalg.solve(Mm,C)); sv=np.linalg.svd(Mm,compute_uv=False); ev=-ev  # u̇=−M⁻¹Cu
            evN=-np.linalg.eigvals(np.linalg.solve(Mm,Nm+C)); Mh=0.5*(Mm @ np.linalg.solve(Mm,Nm+C)+(Mm @ np.linalg.solve(Mm,Nm+C)).T)
            print("   （N 項つき＝凍結した瞬間の作用素 −M⁻¹(N+UC)）max Re λ=%+.2e・ρh=%.3f・対称部 sym(N+C) の最小固有値/‖C‖=%.2e"%(evN.real.max(),np.abs(evN).max()*h,np.linalg.eigvalsh(0.5*((Nm+C)+(Nm+C).T)).min()/np.linalg.norm(C)))
            print("N=%d r=%g θ=%g：max Re λ=%+.2e・ρ(λ)h=%.3f・σ_min(M)=%.2e・cond(M)=%.2e・‖C+Cᵀ‖/‖C‖=%.2e"%(N,r,th,ev.real.max(),np.abs(ev).max()*h,sv.min(),sv.max()/sv.min(),np.linalg.norm(C+C.T)/np.linalg.norm(C)))
