import sys; sys.argv=[sys.argv[0]]
exec(open('s249_pair_form.py').read().split("if __name__=='__main__':")[0])
import numpy as np
from numpy.polynomial.legendre import leggauss
g,w=leggauss(120)
cells=range(-4,4)
X=np.concatenate([k+0.5+0.5*g for k in cells]); Wt=np.concatenate([0.5*w for k in cells]); ph=phi(X)
print("φ̃ の総和（∫φ̃）=%.12f  中心の求めは Σ_k φ̃(x−k)=1 を確認済"%np.sum(Wt*ph), " ∫σφ̃=%.6f"%np.sum(Wt*ph*X))
def Fhat(om):
    # φ̂(ω)=∫φ̃(σ)e^{−iωσ}dσ（台の中心のずれは位相だけ：|φ̂| を使う）
    return np.abs(np.sum(Wt*ph*np.exp(-1j*om*X)))
for N in (8,12,16,32):
    th=2*np.pi/N; Lr=6
    def r(j):
        n=np.array([j+N*l for l in range(-Lr,Lr+1)],float); f=np.array([Fhat(th*x)**2 for x in n])
        return np.sum(n*f)/np.sum(n*n*f)
    r1=r(1); rs={j:r(j) for j in range(-N//2+1,N//2+1) if j!=1}
    mx=max(rs.values()); jm=max(rs,key=rs.get)
    # 面積 A=πΣ n|ẑ|²，D=Σ n²|ẑ|²×(定数)：1−r₁ と ε_N=1−√r₁
    print("N=%2d：R_c/R=φ̂(θ)=%.6f  1−r₁=%.3e  ε_N=1−√r₁=%.3e  他の r_j の最大=%.6f（j=%d）  r₁>1/2≥r_j：%s"%(N,Fhat(th),1-r1,1-np.sqrt(r1),mx,jm, r1>0.5 and mx<=0.5+1e-12))
# 直接：ランダム係数で A≤(r₁/2θ)D、正多角形（j=1）で等号
print("離散の Wirtinger の直接の確認：A/D の最大（乱数 400 配置・正多角形・正多角形＋小さい摂動）と r₁/(2θ)")
for N in (8,16):
    th=2*np.pi/N; gg,ww=leggauss(10); sig=np.concatenate([k+0.5+0.5*gg for k in range(N)]); wt=np.concatenate([0.5*ww for k in range(N)])
    def per(s,j,der=0): return sum(phi(s-j+k*N,der) for k in (-1,0,1))
    P=np.array([per(sig,j) for j in range(N)]).T; dP=np.array([per(sig,j,1) for j in range(N)]).T
    def AD(cx,cy):
        x,y,xd,yd=P @ cx,P @ cy,dP @ cx,dP @ cy; A=0.5*np.sum(wt*(x*yd-y*xd)); D=np.sum(wt*(xd**2+yd**2)); return A,D
    n=np.array([1+N*l for l in range(-6,7)],float); f=np.array([Fhat(th*x)**2 for x in n]); r1=np.sum(n*f)/np.sum(n*n*f)
    bound=r1/(2*th); rng=np.random.default_rng(0); best=0
    for t in range(400):
        cx,cy=rng.standard_normal(N),rng.standard_normal(N); A,D=AD(cx,cy)
        if A>0: best=max(best,A/D)
    k=np.arange(N); cx,cy=np.cos(th*k),np.sin(th*k); Ap,Dp=AD(cx,cy)
    pert=[AD(cx+1e-2*rng.standard_normal(N),cy+1e-2*rng.standard_normal(N)) for _ in range(200)]; bp=max(a/d for a,d in pert)
    print("N=%d：正多角形 A/D=%.10f（式 r₁/(2θ)=%.10f）／乱数の最大 %.4f／正多角形＋摂動の最大 %.10f"%(N,Ap/Dp,bound,best,bp))
