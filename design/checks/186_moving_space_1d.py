"""186 の 15 節の (A4)：空間が界面と共に替わる分の、1 次元の小さい模型。

固定の一様な格子の 4 次スプラインの L2 射影 P_n、領域 [A,B] と流れ X(x) = x + tau a(x)、T は流れによる運び。
1 歩の量 ||P_{n+1} T (I-P_n) u|| の傾きを、端の切れ方 6 通りの最大で読む。
(甲) 端あり・平行移動、(丙) 端あり・変わる流れ、(乙) 端なし（周期）・変わる流れ。
覆わない物：2 次元、弱い界面の拘束、階数の替わり。道具の行：4 次多項式で丸め。
"""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from numpy.polynomial.legendre import leggauss
gx,gw=leggauss(8)
def bs(p,x,h):  # values of cardinal B-splines nonzero at x: return (first index, p+1 values)
    k=np.floor(x/h).astype(int); s=x/h-k
    V=np.zeros((len(x),p+1)); V[:,0]=1
    for d in range(1,p+1):
        W=np.zeros_like(V)
        for j in range(d+1):
            # B_{k-d+j} degree d on uniform knots
            if j>0: W[:,j]+= (s+d-j)/d*V[:,j-1]
            if j<d: W[:,j]+= (1-s+j)/d*V[:,j]
        V=W
    return k-p,V
def quad(a,b,brk):
    e=np.unique(np.r_[a,b,brk[(brk>a+1e-14)&(brk<b-1e-14)]])
    m=(e[1:]+e[:-1])/2; r=(e[1:]-e[:-1])/2
    return (m[:,None]+r[:,None]*gx).ravel(),(r[:,None]*gw).ravel()
def ev(c,i0,p,x,h):
    k,V=bs(p,x,h); return sum(V[:,j]*c[k+j-i0] for j in range(p+1))
def mat(p,x,h,i0,n):
    k,V=bs(p,x,h); M=np.zeros((len(x),n)); r=np.arange(len(x))
    for j in range(p+1): M[r,k+j-i0]+=V[:,j]
    return M
def proj(vals,x,w,p,h,i0,n):
    M=mat(p,x,h,i0,n); s=np.sqrt(w)
    act=np.abs(M).max(0)>0
    A=M[:,act]*s[:,None]; d=np.linalg.norm(A,axis=0)
    c=np.zeros(n); c[act]=np.linalg.lstsq(A/d,vals*s,rcond=1e-13)[0]/d
    return c

p = 4
def inv(X,a,tau):
    x=X.copy()
    for _ in range(60): x=X-tau*a(x)
    return x
def one(N,ratio,th,flow,ends,poly=False):
    h=1/N; tau=ratio*h
    a=(lambda x:1+0*x) if flow=='c' else (lambda x:1+.5*np.sin(2*np.pi*x))
    if ends: u=lambda x:(1+x)**p
    else: u=lambda x:np.sin(2*np.pi*x+.3)+.5*np.cos(4*np.pi*x)
    i0=-p-1; nb=int(1.6*N)+2*p+6; g=np.arange(-3,int(1.6*N)+4)*h
    if ends:
        A=(3+th)*h; B=A+.7; u0=u; u=(u0 if poly else (lambda x:np.sin(12*(x-A)+.3))); F=lambda x:x+tau*a(x)
        x,w=quad(A,B,g); c=proj(u(x),x,w,p,h,i0,nb)
        W=lambda y:u(y)-ev(c,i0,p,y,h)
        X,WW=quad(F(A),F(B),np.r_[g,F(g)]); val=W(inv(X,a,tau))
        d=proj(val,X,WW,p,h,i0,nb); r=ev(d,i0,p,X,h)
        band=(X<F(A)+6*h)|(X>F(B)-6*h)
        return np.sqrt(np.sum(WW*val**2)),np.sqrt(np.sum(WW*r**2)),np.sqrt(np.sum((WW*r**2)[~band]))
    M=lambda x:(lambda k,V:(k,V))(*bs(p,x,h))
    def pj(vals,x,w):
        k,V=bs(p,x,h); A=np.zeros((len(x),N)); r=np.arange(len(x))
        for j in range(p+1): A[r,(k+j)%N]+=V[:,j]
        s=np.sqrt(w); return np.linalg.lstsq(A*s[:,None],vals*s,rcond=1e-13)[0]
    def e(c,x):
        k,V=bs(p,x,h); return sum(V[:,j]*c[(k+j)%N] for j in range(p+1))
    G=np.arange(-N,2*N+1)*h; F=lambda x:x+tau*a(x)
    x,w=quad(0,1,G); c=pj(u(x),x,w); W=lambda y:u(y)-e(c,y)
    X,WW=quad(0,1,np.r_[G,F(G)]); val=W(inv(X,a,tau)); r=e(pj(val,X,WW),X)
    q=np.sqrt(np.sum(WW*r**2)); return np.sqrt(np.sum(WW*val**2)),q,q
print("道具（4 次多項式：丸め）",["%.0e"%q for q in one(16,.3,.4,'v',True,True)])
Ns=(20,40,80,160)
for name,flow,ends in (("甲 端あり・平行移動",'c',True),("乙 端なし・変わる流れ",'v',False),("丙 端あり・変わる流れ",'v',True)):
    for ratio in (.4,.1):
        T=[]
        for N in Ns:
            R=np.array([one(N,ratio,th,flow,ends) for th in ((.05,.2,.4,.6,.8,.95) if ends else (0,))])
            T.append(R.max(0))
        T=np.array(T); S=np.log2(T[:-1]/T[1:])
        print(name,f"tau/h={ratio}: ‖w‖",*["%.1e"%q for q in T[:,0]],"| ‖PTw‖",*["%.1e"%q for q in T[:,1]],"傾き",*["%.2f"%q for q in S[:,1]],"| 端から 6h より外",*["%.0e"%q for q in T[:,2]],flush=True)
