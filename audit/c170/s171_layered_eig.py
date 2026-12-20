# 既知の答え：2 層の周期の拡散 ρu_t=(μu_x)_x の固有値（Floquet・Bloch=0）と s168 の作用素 R の固有値（形 a・b）の比べ。
import numpy as np, sys
from scipy.optimize import brentq
sys.path.insert(0,'.')
from s168_stage2_diffusion import operators
def exact(l1,l2,r1,m1,r2,m2,nroots=4):
    # ν>0：κ_i=√(ν ρ_i/μ_i)・Z_i=μ_iκ_i・cos(κ1 l1)cos(κ2 l2) − ½(Z1/Z2+Z2/Z1) sin(κ1 l1) sin(κ2 l2) − 1 = 0
    f=lambda nu:(lambda k1,k2,Z1,Z2:np.cos(k1*l1)*np.cos(k2*l2)-0.5*(Z1/Z2+Z2/Z1)*np.sin(k1*l1)*np.sin(k2*l2)-1)(np.sqrt(nu*r1/m1),np.sqrt(nu*r2/m2),m1*np.sqrt(nu*r1/m1),m2*np.sqrt(nu*r2/m2))
    grid=np.linspace(1e-6,400,40001); v=np.array([f(x) for x in grid]); out=[]
    for i in range(len(grid)-1):
        if v[i]*v[i+1]<0: out.append(brentq(f,grid[i],grid[i+1]))
    return out[:nroots]
if __name__=='__main__':
    r2_,m2_=2.0,3.0
    for N in (32,64,128):
        h=1/N;k1=N//4;k2=3*N//4;th1,th2=0.3,0.6
        s1=(k1+th1)*h;s2=(k2+th2)*h; l2=s2-s1; l1=1-l2
        ex=exact(l1,l2,1.0,1.0,r2_,m2_)
        out=[]
        for form in ('a','b'):
            M,K,rho,mu=operators(N,k1,th1,k2,th2,r2_,m2_,form); ev=np.linalg.eigvals(np.linalg.solve(M,K)); ev=np.sort(-ev.real[ev.real<-1e-6])[:4]
            out.append(ev)
        print("N=%d 厳密（ν=−λ）：%s"%(N,np.array2string(np.array(ex),precision=5)))
        for form,ev in zip('ab',out): print("   形 %s：%s 誤差 %s"%(form,np.array2string(ev,precision=5),np.array2string(ev[:len(ex)]-np.array(ex)[:len(ev)],precision=2)))
