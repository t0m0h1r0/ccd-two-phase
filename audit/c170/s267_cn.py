import sys; sys.argv=[sys.argv[0]]
exec(open('s249_pair_form.py').read().split("if __name__=='__main__':")[0])
import numpy as np
# 周期 L=1 の線上、h=1/N。S=span φ̃(Ns−j)、T=S′（導関数の空間）。f=exp(sin 2πs)+cos(6πs) の L² 射影の誤差と S の H¹ 誤差
g=np.polynomial.legendre.leggauss(12); 
def basis(N,der=0,M=None):
    M=M or 8*N; s=(np.arange(M)+0.5)/M; # 中点則（周期滑らかなので十分）
    B=np.zeros((N,M))
    for j in range(N):
        v=np.zeros(M)
        for k in (-1,0,1):
            v+=np.array([phi(N*x-j+k*N,der) if der==0 else phi(N*x-j+k*N,der) for x in s])
        B[j]=v*(N**der)
    return s,B
f=lambda s: np.exp(np.sin(2*np.pi*s))+np.cos(6*np.pi*s)
df=lambda s: np.exp(np.sin(2*np.pi*s))*np.cos(2*np.pi*s)*2*np.pi-6*np.pi*np.sin(6*np.pi*s)
res=[]
for N in (8,16,32,64):
    s,B=basis(N,0,16*N); s,D=basis(N,1,16*N); w=1/len(s)
    def proj(Bm,fv):
        G=Bm @ Bm.T*w; c=np.linalg.solve(G+1e-300*np.eye(len(G)),Bm @ fv*w); return c @ Bm
    fs=f(s); e0=proj(B,fs)-fs
    # H¹：S 内の H¹ 最良（L²+導関数）
    G=(B @ B.T+D @ D.T/(1))*w; # 重みなしの H¹（h 依存は定数）
    c=np.linalg.solve(G,(B @ fs+D @ df(s))*w); eh1=np.sqrt(np.sum((c @ B-fs)**2+(c @ D-df(s))**2)*w)
    # T=S′ の L² 射影、目標 f′
    ep=proj(D,df(s))-df(s)
    res.append((N,np.sqrt(np.sum(e0**2)*w),eh1,np.sqrt(np.sum(ep**2)*w)))
for a,b in zip(res,res[1:]):
    print(a[0],"L2(S) %.2e H1(S) %.2e L2(T) %.2e | 傾き %.2f %.2f %.2f"%(a[1],a[2],a[3],np.log2(a[1]/b[1]),np.log2(a[2]/b[2]),np.log2(a[3]/b[3])))
