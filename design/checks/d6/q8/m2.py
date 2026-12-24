import numpy as np, sys
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.linalg import solve_triangular, cholesky
p=4; GX,GW=np.polynomial.legendre.leggauss(6)
def bs(u):  # 4次の基本スプライン（台 [0,5]）と微分
    from scipy.interpolate import BSpline
    b=BSpline.basis_element(np.arange(6.),extrapolate=False); return np.nan_to_num(b(u)),np.nan_to_num(b.derivative()(u))
class G:
    def __init__(s,N,r,L=.5,mu=1.):
        s.N=N;s.h=1/N;s.r=r;s.I=[(0.,L),(L,1.)];s.L=L;s.mu=mu
    def table(s,off):  # 相ごと：物質の座標の格子の線 off+i h
        T=[]
        for a,b in s.I:
            lo=int(np.ceil((a-off)/s.h-1e-12));hi=int(np.floor((b-off)/s.h+1e-12)) # 切れていないセル lo..hi-1
            T.append((lo,hi))
        return T
    def pts(s,offs):
        br=np.concatenate([[0,s.L,1.]]+[(o+np.arange(-1,s.N+2)*s.h) for o in offs]);br=np.unique(br[(br>=0)&(br<=1)])
        br=br[np.r_[True,np.diff(br)>1e-14]];d=np.diff(br)
        y=(br[:-1,None]+d[:,None]*(GX+1)/2).ravel();w=(d[:,None]*GW/2).ravel();return y,w
    def space(s,off,drop=0):  # Z の、相ごとの基底の係数の行列。評価用の情報を返す
        out=[]
        for (a,b),(lo,hi),dr in zip(s.I,s.table(off),(drop,0)):
            lo0=lo;lo=lo+dr
            i0=int(np.floor((a-off)/s.h+1e-12))-p; i1=int(np.ceil((b-off)/s.h-1e-12))-1 # 触れる基底 i0..i1
            inn=np.arange(lo-p,hi) # 切れていないセルを持つ基底
            idx=np.arange(min(i0,inn[0]),max(i1,inn[-1])+1);E=np.zeros((len(idx),len(inn)))
            for k,i in enumerate(idx):
                if inn[0]<=i<=inn[-1]:E[k,i-inn[0]]=1
                else:
                    J=np.arange(5) if i<inn[0] else np.arange(len(inn)-5,len(inn))
                    for j in J:E[k,j]=np.prod([(i-inn[q])/(inn[j]-inn[q]) for q in J if q!=j])
            out.append((idx,E))
        def raw(y,ph):
            idx,E=out[ph];u=(y[:,None]-off)/s.h-idx;b,d=bs(u);return b @ E,d @ E/s.h
        n0,n1=out[0][1].shape[1],out[1][1].shape[1]
        def full(y,sid=None):
            ph=(y>s.L).astype(int);V=np.zeros((len(y),n0+n1));D=V.copy()
            for q,sl in((0,slice(0,n0)),(1,slice(n0,n0+n1))):
                m=ph==q;v,d=raw(y[m],q);V[m,sl]=v;D[m,sl]=d
            return V,D
        e=1e-13;c1=np.c_[raw(np.array([s.L]),0)[0],-raw(np.array([s.L]),1)[0]]
        c2=np.c_[raw(np.array([0.]),0)[0],-raw(np.array([1.]),1)[0]]
        C=np.r_[c1,c2];Q=np.linalg.svd(C)[2][2:].T
        y,w=s.pts([off]);V,D=full(y);V=V @ Q;D=D @ Q;rho=np.where(y>s.L,s.r,1.)
        R=cholesky(V.T @ ((w*rho)[:,None]*V));Qi=Q @ np.linalg.inv(R);D=V*0+D @ np.linalg.inv(R)
        A=s.mu*D.T @ (w[:,None]*D)
        Zf=np.c_[(y<s.L)*1.,(y>s.L)*np.cos(2*np.pi*y)];zz=(V @ np.linalg.inv(R)).T @ ((w*rho)[:,None]*Zf)
        return dict(off=off,f=lambda y:full(y)[0] @ Qi,A=A,z=zz,T=s.table(off))
    def cross(s,a,b):
        y,w=s.pts([a['off'],b['off']]);rho=np.where(y>s.L,s.r,1.);return a['f'](y).T @ ((w*rho)[:,None]*b['f'](y))
def ops(g,kind,th,tau,V=1.):
    N=g.N;h=g.h
    seq=[]
    if kind=='A':seq=[(th*h,)*3]
    elif kind=='D':pass
    elif kind=='C':d=V*tau/4;seq=[(d,-d,d)]
    else:seq=[((n+th)*V*tau,(n+th+.5)*V*tau,(n+th+1)*V*tau) for n in range(round(h/(V*tau)))]
    O=[];sp={}
    if kind=='D':
        A=g.space(th*h);B=g.space(th*h,1);nb=len(B['A']);C=g.cross(B,A)
        assert nb==len(A['A'])-1 and abs(C @ C.T-np.eye(nb)).max()<1e-8  # 入れ子
        return [(2*C.T @ np.linalg.solve(np.eye(nb)+tau/2*B['A'],C)-np.eye(nb+1),A['z'],A['z'])],0
    def S(o):
        k=round(o/h*1e9)
        if k not in sp:sp[k]=g.space(o)
        return sp[k]
    sw=0
    for a,b,c in seq:
        A,B,C=S(a),S(b),S(c);nb=len(B['A'])
        Kst=np.linalg.solve(np.eye(nb)+tau/2*B['A'],g.cross(B,A))
        O.append((2*g.cross(C,B) @ Kst-g.cross(C,A),A['z'],C['z']))
        sh=lambda T:T
        sw+=(A['T']!=B['T'])+(B['T']!=C['T'])
    return O,sw
def gain(O,tau,nt,test=False):
    # 滑る列：周期ごとに格子が h ずれるだけで、直交基底の座標の取り直しが要る → 端の空間の回し行列で受ける
    P=len(O);S=[o[0] for o in O];za=[o[1] for o in O];zc=[o[2] for o in O]
    dims=[S[k%P].shape[1] for k in range(nt)]+[S[(nt-1)%P].shape[0]]
    st=np.r_[0,np.cumsum(dims)];n=st[-1];rt=np.sqrt(tau)
    def F(x):
        e=x[:st[1]].copy();o=np.zeros((nt,2))
        for k in range(nt):
            q=k%P;f=S[q] @ e+rt*x[st[k+1]:st[k+2]];o[k]=(zc[q].T @ f-za[q].T @ e)/rt;e=f
        return o
    def Ft(o):
        x=np.zeros(n);l=np.zeros(dims[-1])
        for k in range(nt-1,-1,-1):
            q=k%P;m=l+zc[q] @ o[k]/rt;x[st[k+1]:st[k+2]]=rt*m;l=S[q].T @ m-za[q] @ o[k]/rt
        x[:st[1]]=l;return x
    if test:
        R=np.random.default_rng(0);x=R.normal(size=n);o=R.normal(size=(nt,2));a=(F(x)*o).sum();b=x @ Ft(o)
        M=np.array([F(v).ravel() for v in np.eye(n)]).T if n<1500 else None
        return abs(a-b)/abs(a),(np.linalg.svd(M,compute_uv=False)[0] if M is not None else None),F,Ft,n
    A=LinearOperator((2*nt,2*nt),matvec=lambda v:F(Ft(v.reshape(nt,2))).ravel(),dtype=float)
    return np.sqrt(eigsh(A,k=1,tol=1e-5,ncv=min(20,2*nt-1),return_eigenvectors=False)[0])
def fixperiod(g,O):
    # 最後の歩の終わりの空間（格子 off+h）と最初の空間（off）は同じ集合。座標の回し C=Q_first^T M Q_last
    return O
