# s172 の作用素の走査：θ₁,θ₂∈{0.1,0.5,0.9}・ρ_B,μ_B∈{1e-3,1,1e3}（全 81 組）・最悪の max Re λ/|λ|max と条件
import numpy as np, sys, itertools
sys.path.insert(0,'.')
from s172_closure_alpha import operators_alpha
N=int(sys.argv[1]); mmax=int(sys.argv[2]); k1=N//4; k2=3*N//4
vals=[1e-3,1.0,1e3]; cn=0;cc=0;worst=-1e9; wa=None; maxim=0; nbad=0; tot=0; rows=[]
for th1,th2 in itertools.product((0.1,0.5,0.9),repeat=2):
    for rB,mB in itertools.product(vals,vals):
        rho,K,mu,cv=operators_alpha(N,k1,th1,k2,th2,rB,mB,mmax,orient=(sys.argv[3] if len(sys.argv)>3 else "A")); R=K/rho[:,None]; ev=np.linalg.eigvals(R)
        rel=ev.real.max()/np.abs(ev).max(); tot+=1
        W=np.diag(rho); cons_n=np.linalg.norm(np.dot(rho,R))/np.linalg.norm(np.dot(W,R),2); cons_c=np.linalg.norm(np.dot(cv,R))/np.linalg.norm(np.dot(W,R),2); cn=max(cn,cons_n); cc=max(cc,cons_c)
        if rel>1e-12: nbad+=1; rows.append((rel,th1,th2,rB,mB))
        if rel>worst: worst=rel; wa=(th1,th2,rB,mB)
        maxim=max(maxim,np.abs(ev.imag).max()/np.abs(ev).max())
print("  節点の和の欠け 最大 %.2e・セルの積分（Euler–Maclaurin の補正つき質量）の欠け 最大 %.2e"%(cn,cc))
print("N=%d mmax=%d：全 %d 組・max Re λ/|λ|max の最悪 %.3e（%s）・>1e-12 の組 %d・max|Im|/|λ| %.2e"%(N,mmax,tot,worst,wa,nbad,maxim))
for r in sorted(rows,reverse=True)[:5]: print("   悪い組：",r)
