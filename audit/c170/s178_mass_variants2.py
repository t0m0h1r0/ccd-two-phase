import numpy as np,sys
sys.path.insert(0,'.')
import s172_closure_alpha as S
for (rB,mB,mmax) in ((10.,10.,3),(2.,3.,3)):
    for name,idx in (("定義どおり（左の延長 v の m 階・[ρu^(m)]=(ρ⁺r_m−ρ⁻)v^(m)）",1),("状態 u の plain な ℓ_m（延長でなく）",2),("[ρ]v^(m)（r_m を 1 とした）",3)):
        out=[]
        for N in (32,64,128):
            rho,K,mu,cv=S.operators_alpha(N,N//4,0.3,3*N//4,0.6,rB,mB,mmax); R=K/rho[:,None]
            c=rho.copy()
            for item in S.LAST_CONTRIB: c=c+item[idx]
            w,V=np.linalg.eig(R); ii=[i for i in np.argsort(-w.real) if abs(w[i])>1][:3]; mx=0
            for i in ii:
                u=V[:,i].real if abs(w[i].imag)<1e-6*abs(w[i]) else V[:,i]; u=u/np.abs(u).max(); mx=max(mx,abs(c@u)/np.sum(rho*np.abs(u)))
            out.append("%.1e"%mx)
        print("(%g,%g) mmax=%d %s：%s"%(rB,mB,mmax,name," ".join(out)))
