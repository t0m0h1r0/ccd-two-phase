# 最良近似（L² 射影）の先頭の誤りの大きさ：x⁶ の残りの l≠0 の成分 c_l=(1+αω²)/ω⁶、ω=2πl。k 階の微分の 2 乗平均 = Σ(ω^k c_l)²
import numpy as np
w=2*np.pi*np.arange(1,200001)
f=lambda a,k:np.sqrt(2*((w**k*(1+a*w*w)/w**6)**2).sum())
for k in (0,1,2): print(k,'階: C4 %.4e CCD %.4e 比 %.3f'%(f(0,k),f(-1/60,k),f(-1/60,k)/f(0,k)))
A=np.linspace(-.04,0,4001)
for k in (1,2): v=[f(a,k) for a in A]; i=int(np.argmin(v)); print(k,'階で最小の α %.5f 比(C4) %.3f'%(A[i],v[i]/f(0,k)))
# 独立の照らし：1 次元、cos(2πx) の L² 射影の誤差（直に組む）
import sys; sys.path.insert(0,'alt31'); import gen; from fractions import Fraction as F
g,wt=np.polynomial.legendre.leggauss(12); g=(g+1)/2; wt=wt/2
for nm,a in (('C4',F(0)),('CCD',F(-1,60))):
    P=np.array([[float(x) for x in p] for p in gen.pieces(a)]); o=[]
    for N in (8,12,16):
        M=np.zeros((N,N)); r=np.zeros(N); B=np.zeros((N,12,N))
        for e in range(N):
            for q in range(6): B[e,:,(e-(2-q))%N]+=np.polyval(P[q][::-1],g)
        X=(np.arange(N)[:,None]+g)/N; u=np.cos(2*np.pi*X); W=wt/N; M=np.einsum('eqi,eqj,q->ij',B,B,W); r=np.einsum('eqi,eq,q->i',B,u,W); c=np.linalg.solve(M,r)
        d=np.sqrt((((B@c-u)**2)*W).sum()); o.append(d/( (2*np.pi/N)**6*f(float(a),0)/np.sqrt(2)))
    print(nm,'射影の誤差 ÷ 式',np.round(o,3))
