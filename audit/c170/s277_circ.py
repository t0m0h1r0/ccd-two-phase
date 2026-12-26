import sys; sys.argv=[sys.argv[0]]
exec(open('s249_pair_form.py').read().split("if __name__=='__main__':")[0])
import numpy as np
from numpy.polynomial.legendre import leggauss
g,w=leggauss(12)
def Bmat(N,dn,dg):
    R=N/(2*np.pi); sig=np.concatenate([k+0.5+0.5*g for k in range(N)]); wt=np.concatenate([0.5*w for k in range(N)])
    th=2*np.pi*sig/N
    Xp=np.stack([-np.sin(th),np.cos(th)],1)           # X′(σ)（|X′|=1）
    nvec=np.stack([np.cos(th),np.sin(th)],1); tvec=Xp
    def per(s,j,der=0): return sum(phi(s-j+k*N,der) for k in (-1,0,1))
    # δX=Σ_j c_j φ̃(σ−j)：未知 c=(cx_0..cx_{N-1}, cy_0..cy_{N-1})
    P=np.array([per(sig,j) for j in range(N)]).T; dP=np.array([per(sig,j,1) for j in range(N)]).T   # (npts,N)
    rows=[]
    # 法線の行：∫ μ_m n·δX dσ
    for m in range(N):
        mu=per(sig,m+dn); a=(wt*mu)[:,None]*nvec[:,0:1]*P; b=(wt*mu)[:,None]*nvec[:,1:2]*P
        rows.append(np.concatenate([a.sum(0),b.sum(0)]))
    # 平均の接線の行
    a=(wt)[:,None]*tvec[:,0:1]*P; b=wt[:,None]*tvec[:,1:2]*P; rows.append(np.concatenate([a.sum(0),b.sum(0)]))
    # 等速の拘束：∫(μ_m−μ_{m+1}) 2 X′·δX′ dσ
    for m in range(N):
        mu=per(sig,m+dg)-per(sig,m+1+dg); a=(wt*mu*2)[:,None]*Xp[:,0:1]*dP; b=(wt*mu*2)[:,None]*Xp[:,1:2]*dP
        rows.append(np.concatenate([a.sum(0),b.sum(0)]))
    return np.array(rows)
print("円の運動学の行列 𝔹（法線 N 本＋平均の接線 1 本＋等速の拘束 N 本、未知 2N）：特異値の最小/最大（最小の 2N 番目）と、その手前の値")
for (dn,dg) in ((0,0.5),(0,0),(0.5,0.5),(0.5,0)):
    out=[]
    for N in (16,32,64,128,256):
        B=Bmat(N,dn,dg); sv=np.linalg.svd(B,compute_uv=False); out.append("N=%d %.2e"%(N,sv[2*N-1]/sv[0]))
    print("(δn,δg)=(%s,%s)：%s"%(dn,dg,"  ".join(out)),flush=True)
# (0,1/2) の最小の特異値の固有ベクトルの波数（長い波か鋸歯か）
for N in (64,128,256):
    B=Bmat(N,0,0.5); U,s,Vt=np.linalg.svd(B); v=Vt[2*N-1]; cx=v[:N]+1j*v[N:]; F=np.abs(np.fft.fft(cx)); k=int(np.argmax(F)); k=min(k,N-k)
    print("N=%d (0,1/2)：最小の特異ベクトルの主の波数 k=%d（鋸歯は k=%d）／最小 %.2e／その次 %.2e／最大 %.2e"%(N,k,N//2,s[2*N-1],s[2*N-2],s[0]))
