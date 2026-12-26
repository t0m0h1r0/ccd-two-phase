import runpy,numpy as np
src=open('s253_ellipse.py').read().split("if __name__")[0]
exec(src)
GX9,GW9=np.polynomial.legendre.leggauss(9); g['build'].__globals__['GX']=GX9; g['build'].__globals__['GW']=GW9
for N in (32,64):
    r1=run(N,1.25,0.8,0.3,'rho',(GX9,GW9)); r2=run(N,1.25,0.8,0.3,'arc',(GX9,GW9))
    print("[求積 9 点] 楕円 α=0.3 N=%d：ρ err=%.2e／弧長 err=%.2e"%(N,r1[1],r2[1]),flush=True)
