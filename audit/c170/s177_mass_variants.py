# E 7794082853 との突き合わせ：質量の c の m の範囲を変えた時の |cᵀu|/(Σρ|u|)（最低次の 3 つの非零モードの最大）。c(M')=ρ+Σ_i Σ_{m=0}^{M'} 寄与
import numpy as np,sys
sys.path.insert(0,'.')
import s172_closure_alpha as S
for (rB,mB,mmax) in ((10.,10.,3),(2.,3.,3),(1.,100.,5)):
    for Mp in (0,1,2,3,mmax):
        out=[]
        for N in (32,64,128):
            rho,K,mu,cv=S.operators_alpha(N,N//4,0.3,3*N//4,0.6,rB,mB,mmax); R=K/rho[:,None]
            contrib=list(S.LAST_CONTRIB)
            c=rho.copy()
            for (m,vec) in contrib:
                if m<=Mp: c=c+vec
            w,V=np.linalg.eig(R); idx=[i for i in np.argsort(-w.real) if abs(w[i])>1][:3]; mx=0
            for i in idx:
                u=V[:,i].real if abs(w[i].imag)<1e-6*abs(w[i]) else V[:,i]; u=u/np.abs(u).max(); mx=max(mx,abs(c@u)/np.sum(rho*np.abs(u)))
            out.append("%.1e"%mx)
        print("(ρ_B,μ_B)=(%g,%g) mmax=%d：m≤%d：N=32・64・128：%s"%(rB,mB,mmax,Mp," ".join(out)))
