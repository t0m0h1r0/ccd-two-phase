# s168 の作用素の走査：N=32・界面 2 つ・θ₁,θ₂∈{0.1,0.5,0.9}・ρ_B,μ_B∈{1e-3,1,1e3}（重い相は ρ_B・μ_B のどちらも 1e-3〜1e3）
import numpy as np, sys, itertools
sys.path.insert(0,'.')
from s168_stage2_diffusion import operators
N=int(sys.argv[1]) if len(sys.argv)>1 else 32
h=1/N; k1=N//4; k2=3*N//4
vals_r=[0.1,1.0,10.0]; vals_m=[1e-3,1.0,1e3]
for form in ('a','b'):
    worst=dict(maxRe=-1e9,cond=0,sigmin=1e9,sym=-1e9,cons=0,imag=0,zero=0)
    arg={}
    for th1,th2 in itertools.product((0.1,0.5,0.9),repeat=2):
        for rB,mB in itertools.product(vals_r,vals_m):
            M,K,rho,mu=operators(N,k1,th1,k2,th2,rB,mB,form)
            try: R=np.linalg.solve(M,K)
            except np.linalg.LinAlgError: print("特異",form,th1,th2,rB,mB); continue
            Mn=M/rho[:,None]; sv=np.linalg.svd(Mn,compute_uv=False)
            ev=np.linalg.eigvals(R); nz=ev[np.abs(ev)>1e-6*np.abs(ev).max()]
            W=np.diag(rho); WR=np.dot(W,R); S=0.5*(WR+WR.T); sm=np.linalg.eigvalsh(S).max()/np.linalg.norm(WR,2)
            cons=np.linalg.norm(np.dot(np.ones(N),WR))/np.linalg.norm(WR,2)
            zero=np.abs(np.dot(R,np.ones(N))).max()
            rec=dict(maxRe=ev.real.max()/np.abs(ev).max(),cond=sv.max()/sv.min(),sigmin=sv.min(),sym=sm,cons=cons,imag=np.abs(nz.imag).max()/np.abs(nz).max(),zero=zero)
            for key in rec:
                better=rec[key]>worst[key] if key in('maxRe','cond','sym','cons','imag','zero') else rec[key]<worst[key]
                if better: worst[key]=rec[key]; arg[key]=(th1,th2,rB,mB)
    print("N=%d 形 %s：（最悪の値；条件=θ₁,θ₂,ρ_B,μ_B）"%(N,form))
    for key,lab in (('sigmin','M の最小特異値（ρ で正規化）'),('cond','M の条件数（正規化）'),('maxRe','max Re λ/|λ|max'),('imag','max|Im λ|/|λ|max'),('sym','sym(WR) の最大固有値/‖WR‖'),('cons','節点の和の保存の欠け ‖1ᵀWR‖/‖WR‖'),('zero','|R1|max（定数）')):
        print("  %s：%.3e  （%s）"%(lab,worst[key],arg[key]))
