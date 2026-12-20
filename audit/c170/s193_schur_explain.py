# B 7804357160 順 2 の (i)(ii)(v)：Bᵀ1=∫ρχ_k・消す案 a*=−C⁻¹Bᵀu の誤差（u=1・滑らかな場・跳びのある場）・T=[I 0;C⁻¹Bᵀ I] の条件数・Schur で修正した基底 ψ_eff=ψ_j−Σ(C⁻¹Bᵀ)_{kj}χ_k の漏れと裾。N=32。
import numpy as np, sys, io, contextlib
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    from s190_exception12_1d import build, Space
N=32
f=lambda x:1+0.5*np.sin(2*np.pi*x/N)+0.25*np.cos(4*np.pi*x/N)
for name,X,Y in (("一般",0.237*N,0.726*N),("格子点一致",8.0,24.0)):
    for r in (1e3,1e6):
        for m in (1,3):
            sp,pts,wts,rho,Psi,C,M,G1,G2,hv=build(N,X,Y,r,m)
            Muu=M[:N,:N]; Mcc=M[N:,N:]; Mcu=M[N:,:N]
            Bt1=Mcu @ np.ones(N); Ci=np.linalg.solve(Mcc,Mcu)      # C⁻¹Bᵀ（(2m)×N）
            one_rho=np.sqrt(np.sum(wts*rho)); nrm=np.sqrt(np.diag(Mcc))     # ‖1‖_ρ・‖χ̂_k‖_ρ
            cosb=np.abs(Bt1)/(one_rho*nrm)
            T=np.eye(N+len(Bt1)); T[N:,:N]=Ci
            print("== %s r=%g m=%d（界面ごとの関数 %d・全 %d 個）"%(name,r,m,m,2*m))
            print("  (i) (Bᵀ1)_k=∫ρχ̂_k：%s｜cos＝|Bᵀ1|/(‖1‖_ρ‖χ̂‖_ρ)：%s"%(np.array2string(Bt1,precision=3),np.array2string(cosb,precision=3)))
            def err(u_nodes,uex,a):
                uh=Psi @ u_nodes+C @ a; d=uh-uex; return np.abs(d).max(),np.sqrt(np.sum(wts*rho*d*d)/np.sum(wts*rho))
            a_star=lambda u:-Ci @ u
            one=np.ones(N); e_1=err(one,np.ones(len(pts)),a_star(one)); e_1B=err(one,np.ones(len(pts)),np.zeros(2*m))
            xs=np.arange(N,dtype=float); un=f(xs); fq=f(pts); eA=err(un,fq,a_star(un)); eB=err(un,fq,np.zeros(2*m))
            # 跳びのある場：f + c·b₁(x;X)（X の界面の 1 階の折れ）
            c=5.0; bq=np.array([sp.bfun(x,X,1) for x in pts]); bn=np.array([sp.bfun(x,X,1) for x in xs])
            chi1=np.array([sp.chi(x,X,1) for x in pts]); n1=np.sqrt(np.sum(wts*chi1**2))
            uk=un+c*bn; ukq=fq+c*bq; a_ex=np.zeros(2*m); a_ex[0]=c*n1
            eKA=err(uk,ukq,a_star(uk)); eKB=err(uk,ukq,np.zeros(2*m)); eKC=err(uk,ukq,a_ex)
            print("  消す案 a*=−C⁻¹Bᵀu の誤差（最大・ρ-L²）：u=1：%.3e・%.3e（a=0 では %.1e・%.1e）｜滑らか f：%.3e・%.3e（a=0：%.3e・%.3e）｜折れ f+5b₁：%.3e・%.3e（a=0：%.3e・%.3e・厳密な a：%.1e・%.1e）"%(e_1[0],e_1[1],e_1B[0],e_1B[1],eA[0],eA[1],eB[0],eB[1],eKA[0],eKA[1],eKB[0],eKB[1],eKC[0],eKC[1]))
            print("  (ii) cond₂(T)=%.3e・‖C⁻¹Bᵀ‖₂=%.3e"%(np.linalg.cond(T),np.linalg.norm(Ci,2)))
            # (v) 修正した基底の漏れ
            jl=int(np.floor(X-1e-9)); heavy=(hv==1)
            out=[]
            for dj in (0,1,2):
                j=jl-dj; psi_eff=Psi[:,j]-C @ Ci[:,j]; l0=np.sum(wts[heavy]*Psi[heavy,j]**2); l1=np.sum(wts[heavy]*psi_eff[heavy]**2)
                out.append("j=%d：ℓ=%.2e→ℓ_eff=%.2e（r·ℓ_eff=%.2e）"%(j,l0,l1,r*l1))
            print("  (v) 漏れ（ψ_j→ψ_j−ΣC⁻¹Bᵀχ̂）：%s"%"・".join(out))
            j=jl; psi_eff=Psi[:,j]-C @ Ci[:,j]
            def tail(col,d):
                mk=(pts>=X+d-0.5)&(pts<=X+d+0.5)&heavy; return np.abs(col[mk]).max()
            print("      裾 ψ_j：%.2e・%.2e・%.2e → ψ_eff：%.2e・%.2e・%.2e（界面から 1・3・5 セル）"%(tail(Psi[:,j],1),tail(Psi[:,j],3),tail(Psi[:,j],5),tail(psi_eff,1),tail(psi_eff,3),tail(psi_eff,5)))
