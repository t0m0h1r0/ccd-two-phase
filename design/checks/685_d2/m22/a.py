import sys; sys.dont_write_bytecode=True; sys.path.insert(0,"../m18")
import numpy as np; from inv import C,make,rows
for kd in ("ellipse","3,.1"):
    for n in (24,48,96,192):
        q=C(n); c=make(kd,q); R1,R2,R3,sp=rows(q,c); B=np.vstack([R1,R2,R3]); X1=c @ q.P1; T=X1/sp; N=-1j*T
        nm=lambda f: np.sqrt((np.abs(f)**2*q.W*sp).sum())
        def K(v,tan): # tan: use (i) row value
            r=np.r_[(q.P*q.W*sp*(np.conj(N)*v).real).sum(1),(q.W*(np.conj(X1)*v).real).sum()*tan,np.zeros(n)]
            s=np.linalg.lstsq(B,r,rcond=1e-13)[0]; assert np.abs(B @ s-r).max()<1e-10; return s[:n]+1j*s[n:]
        d=np.linalg.solve(q.G,(q.P*q.W) @ N); s=K(-(d @ q.P),0); dn=lambda z:(np.conj(N)*(z @ q.P)).real
        Gm=(q.M*q.W) @ q.M.T
        def g(z): p=np.linalg.solve(Gm,(q.M*q.W) @ (np.conj(X1)*(z @ q.P1)).real); return p-p.mean()
        a=np.cos(4*np.pi*q.t/n); out=[]
        for k in (round(.4*n),3):
            nu=np.linalg.solve(q.G,(q.P*q.W) @ np.cos(2*np.pi*k*q.t/n)); ds=(nu @ q.P1)/sp; v=a*ds*N; r=(np.conj(N)*(v-K(v,1) @ q.P)).real; out+= [nm(r)/nm(ds),nm(r)/nm(nu @ q.P)]
        print(kd,n,"A1 %.2e"%(nm(dn(d+s))/nm(dn(d))),"A2 diff %.1e size %.2e"%(np.abs(g(d+s)-g(d)).max()/np.abs(g(d)).max(),np.abs(g(d)).max()/np.abs(X1).mean()),"B1 %.3f ctl %.3f B2 %.2e"%(out[0],out[1],out[2]),flush=True)
