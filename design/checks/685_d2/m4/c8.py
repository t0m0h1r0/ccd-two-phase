import tv;from tv import *
# 帽子のセルだけを、w の Q2 の係数全部にわたる上限（比 = 線形写像のノルム）で読む: 乱数の最大に頼らない
def Kq():                                          # 1 セルの Q2 の ∫|∇w|^2 の行列（18 係数、h に依らない）
    t,wt=np.polynomial.legendre.leggauss(4);t=(t+1)/2;wt=wt/2
    l=L(t);d=np.array([4*t-3,4-8*t,4*t-1]);M=np.einsum('iq,jq,q->ij',l,l,wt);D=np.einsum('iq,jq,q->ij',d,d,wt)
    return np.kron(np.eye(2),np.kron(D,M)+np.kron(M,D))
G=Kq();ev_,U=np.linalg.eigh(G);keep=ev_>1e-10;Wh=U[:,keep]/np.sqrt(ev_[keep])
class One:
    """係数 1 セルだけの w（隣の値は見ない。field は小片のセルの側の Q2 で読む）"""
    def __init__(s,N,cl,c): s.N=N;s.cl=np.array(cl);s.k=c.reshape(2,3,3)
    def __call__(s,P,cl=None):
        t=P*s.N-s.cl;a,b=L(t[:,0]),L(t[:,1]);r=np.einsum('dij,iq,jq->qd',s.k,a,b);cl=np.floor(P*s.N).astype(int) if cl is None else cl
        return r*np.all(cl==s.cl,1)[:,None]
def sup(N,c,R,cl):
    cols=[]
    for q in range(Wh.shape[1]):
        w=One(N,cl,Wh[:,q]);f,_,_=field(N,c,R,w);T=f[cl];A=np.array([t[:3] for t in T]).mean(1);cols.append(np.array([t[3] for t in T])-w(A,np.tile(cl,(len(A),1))))
    M=np.array(cols);return max(np.linalg.norm(M[:,i],2) for i in range(M.shape[1]))
if __name__=='__main__':
    for cap in (True,):
        tv.CAP=cap
        for k,N in ((2,6),(4,10),(8,18),(16,34),(32,66)):
            o=[]
            for eps in (1/(10*k),1/(30*k),1e-3,1e-5):
                c=np.array([.5+.37/N,.5]);w0=One(N,(0,0),np.zeros(18));f,_,_=field(N,c,(k+eps)/N,w0);Sx=int(np.floor(c[0]*N))
                o.append(max(sup(N,c,(k+eps)/N,(Sx,y)) for y in (N//2+k,N//2+k-1)))
            print('一様' if cap else '置かない','R/h',k,'帽子のセルとその下の上限',np.round(o,2),flush=True)
        print('対照: 切れていないセル %.2f'%sup(6,np.array([.5,.5]),.2,(0,0)))
