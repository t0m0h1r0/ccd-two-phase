"""研究 #482 B 7971867073：2 本目の歪みを入れた空間の圧力の頑健性と、乗数に滑らかな圧力の跡を足す形（C）。
周期の箱、速度＝curl(S⊗S) を相ごと ＋ 小片ごとの W4={(1,0),(0,1),w1,w2}、S＝CCD の節点値の再構成（Chu・Fan の内部の 2 行＋区分 5 次の Hermite）。
乗数：線分ごとの定数（Q=False）／ それに S⊗S の跡（相の面は相ごと、界面は別の 1 つ）を足す（Q=True）。
射影 a = argmin ‖a−∇p‖（拘束つき）。厳密な答えは a=0。CREST の方式そのものではない小さい模型（密度比 1）。"""
import numpy as np, importlib.util, sys
s=importlib.util.spec_from_file_location("g",__file__.replace("482_w4_multiplier","482_cut_piece_3comp")); g=importlib.util.module_from_spec(s); s.loader.exec_module(g)
P2=2*np.pi
def jets(N):
    """節点値 → (f, h f', h^2 f'') の 3 つの N×N の行列"""
    I=np.eye(N); Sp=np.roll(I,1,axis=1); Sm=Sp.T          # (Sp f)_i = f_{i+1}
    A=np.block([[7/16*(Sp+Sm)+I, -(Sp-Sm)/16],[9/8*(Sp-Sm), I-(Sp+Sm)/8]])
    B=np.vstack([15/16*(Sp-Sm), 3*(Sp-2*I+Sm)])
    X=np.linalg.solve(A,B); return I,X[:N],X[N:]
def hermite(t):
    """区分 5 次：(左の f, hf', h2f'', 右の…) の 6 本の値と t の微分"""
    V=np.array([[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,2,0,0,0],[1,1,1,1,1,1],[0,1,2,3,4,5],[0,0,2,6,12,20]],float)
    C=np.linalg.inv(V)                                     # 単項の係数 = C @ データ
    M=np.array([t**k for k in range(6)]).T; D=np.array([k*t**max(k-1,0) for k in range(6)]).T
    return M@C, D@C
class Space:
    def __init__(s,N):
        s.N=N; s.h=1/N; J=jets(N)
        # cell i の 6 個の局所データ ← 節点値
        s.loc=[np.array([J[0][i],J[1][i],J[2][i],J[0][(i+1)%N],J[1][(i+1)%N],J[2][(i+1)%N]]) for i in range(N)]
    def eval(s,i,j,X,Y):
        """セル (i,j) の局所座標 X,Y∈[0,1] で ψ, ψ_x, ψ_y（点 × N^2）"""
        Vx,Dx=hermite(X); Vy,Dy=hermite(Y)
        ax = Vx @ s.loc[i]; dx = Dx @ s.loc[i] / s.h; ay = Vy @ s.loc[j]; dy = Dy @ s.loc[j] / s.h
        m=lambda a,b:(a[:,:,None]*b[:,None,:]).reshape(len(X),-1)
        return m(ax,ay), m(dx,ay), m(ax,dy)
def tri_rule(n=11):
    x,w=np.polynomial.legendre.leggauss(n); x=(x+1)/2; w=w/2
    U,V=np.meshgrid(x,x,indexing='ij'); W=np.outer(w,w)
    return U.ravel(), (V*(1-U)).ravel(), (W*(1-U)).ravel()
TU,TV,TW=tri_rule()
def run(N,pcs,nphase,p_fn,use_q,nw=4):
    """pcs=[(i,j,ph,poly[(点,札)])]"""
    h=1/N; sp=Space(N); n2=N*N
    npsi=nphase*n2; ndof=npsi+nw*len(pcs)
    G=np.zeros((ndof,ndof)); b=np.zeros(ndof)
    segs={}; 
    def seg(key):
        if key not in segs: segs[key]=dict(row=np.zeros(ndof), L=0.0, q=[])
        return segs[key]
    for k,(i,j,ph,P) in enumerate(pcs):
        o=np.array([i*h,j*h]); pts=[p for p,_ in P]
        X=[];Y=[];W=[]
        for t in range(1,len(pts)-1):
            a,bb,c=pts[0],pts[t],pts[t+1]
            J=abs((bb-a)[0]*(c-a)[1]-(bb-a)[1]*(c-a)[0])
            X.append(a[0]+(bb-a)[0]*TU+(c-a)[0]*TV); Y.append(a[1]+(bb-a)[1]*TU+(c-a)[1]*TV); W.append(J*TW)
        X=np.concatenate(X);Y=np.concatenate(Y);W=np.concatenate(W)
        xc=(W@X)/W.sum(); yc=(W@Y)/W.sum()
        def wf(x,y):   # W4 の値（4 本, x 成分, y 成分）。長さは h で尺度
            a=(x-xc)/h; c=(y-yc)/h; z=0*x; u=1+z
            return np.array([u,z,a,c]).T[:,:nw], np.array([z,u,-c,a]).T[:,:nw]
        def local(x,y):
            _,px,py=sp.eval(i,j,(x-o[0])/h,(y-o[1])/h)
            wx,wy=wf(x,y)
            return np.hstack([py*h,wx]), np.hstack([-px*h,wy])    # curl ψ を h で尺度
        idx=np.r_[ph*n2+np.arange(n2), npsi+nw*k+np.arange(nw)]
        ux,uy=local(X,Y)
        G[np.ix_(idx,idx)]+=(ux*W[:,None]).T@ux+(uy*W[:,None]).T@uy
        gx,gy=p_fn(X,Y); b[idx]+=(ux*W[:,None]).T@gx+(uy*W[:,None]).T@gy
        for e,(p,l) in enumerate(P):
            q=P[(e+1)%len(P)][0]; d=q-p; L=np.linalg.norm(d)
            if L<1e-11: continue
            nn=np.array([d[1],-d[0]])/L
            x=p[0]+d[0]*g.T; y=p[1]+d[1]*g.T; w=g.W*L
            mid=(p+q)/2
            if isinstance(l,tuple): key=('a',i,j,l[1],l[2]); sgn=1.0       # 両側とも外向きの法線：和が跳び
            else:
                ax_=0 if l in 'EW' else 1; fi,fj=i,j
                if l=='W': fi=(i-1)%N
                if l=='S': fj=(j-1)%N
                key=('f',ax_,fi,fj,ph,int(round((mid[1-ax_]-(j if ax_==0 else i)*h)/h*1e7))); sgn=1.0
            S=seg(key)
            ux,uy=local(x,y); vn=sgn*(ux*nn[0]+uy*nn[1])        # 面は外向きの法線で和＝跳び
            S['row'][idx]+=w@vn; S['L']=L
            Sv,_,_=sp.eval(i,j,(x-o[0])/h,(y-o[1])/h)
            space=nphase if key[0]=='a' else ph                 # 界面の滑らかな分は別の 1 つ
            S['q'].append((space,idx,(w[:,None]*vn),Sv,w@Sv) if len(S['q'])==0 else (space,idx,(w[:,None]*vn),Sv,None))
            S.setdefault('w',w)
    keys=list(segs); C0=np.array([segs[k]['row'] for k in keys])/h
    rows=C0; Tq=None
    if use_q:
        nsp=nphase+(1 if any(k[0]=='a' for k in keys) else 0)
        R=np.zeros((nsp*n2,ndof)); TR=np.zeros((len(keys),nsp*n2))
        for m,k in enumerate(keys):
            for space,idx,wvn,Sv,integ in segs[k]['q']:
                R[np.ix_(space*n2+np.arange(n2),idx)]+=Sv.T@wvn/h
                if integ is not None: TR[m,space*n2:(space+1)*n2]=integ
        # q は、相の面と界面の上の跡が 0 でない組へ落とす（延長の余り分を除く）
        U,sv,_=np.linalg.svd(R,full_matrices=False); keep=sv>1e-9*sv[0]; Tq=U[:,keep]; Tqc=Tq
        rows=np.vstack([C0,Tq.T@R]); Tq=TR@Tq
    ew,ev=np.linalg.eigh(G); k_=ew>1e-12*ew[-1]; T=ev[:,k_]/np.sqrt(ew[k_])
    A=rows@T
    nr=np.linalg.norm(A,axis=1); nr[nr<1e-12]=1
    U,sv,Vt=np.linalg.svd(A/nr[:,None],full_matrices=False)
    rank=int((sv>1e-9*sv[0]).sum())
    z=T.T@b; z=z-Vt[:rank].T@(Vt[:rank]@z)
    null=A.shape[0]-rank; nfun=0
    # 零の向きの力積（線分の積分 / 長さ）が定数か
    Uf,svf,_=np.linalg.svd(A/nr[:,None],full_matrices=True)
    K=Uf[:,rank:]/nr[:,None]; spread=0.0
    if K.shape[1]:
        L=np.array([segs[k]['L'] for k in keys]); n0=len(keys)
        J=K[:n0]*L[:,None]/h
        if use_q: J=J+Tq@K[n0:]/h
        mean=J/L[:,None]; mean=mean-mean.mean(axis=0)
        # 乗数の関数 λ(x)=c+q(x) の線分の上の L2 を 1 とした時の、平均の力積（定数を除く）の最大
        blocks=[]
        for m,k in enumerate(keys):
            space,_,_,Sv,_=segs[k]['q'][0]; val=np.outer(np.ones(len(Sv)),K[m])/h*1.0
            if use_q: val=val+Sv@(Tqc[space*n2:(space+1)*n2]@K[n0:])/h
            blocks.append(np.sqrt(segs[k]['w'])[:,None]*val)
        Lm=np.vstack(blocks); U_,s_,V_=np.linalg.svd(Lm,full_matrices=False); nz=s_>1e-7*s_[0]
        spread=np.abs(mean@(V_[nz].T/s_[nz])).max()*h; nfun=int(nz.sum())
    return np.linalg.norm(z), (null,nfun), spread, int(k_.sum())-rank
def full(N):
    h=1/N
    return [(i,j,0,[(np.array([i,j])*h,'S'),(np.array([i+1,j])*h,'E'),(np.array([i+1,j+1])*h,'N'),(np.array([i,j+1])*h,'W')]) for i in range(N) for j in range(N)]
def band45(N,c): return g.pieces(N,(-1,1),c/N,0.5,1.0)
def grad(kind):
    def f(x,y):
        a=P2*x; b=P2*y
        if kind=='xy': return P2*np.cos(a)*np.sin(b), P2*np.sin(a)*np.cos(b)      # p=sin sin
        if kind=='x':  return P2*np.cos(a), 0*x                                    # p=sin 2πx
        return P2*np.cos(a+b+0.3), P2*np.cos(a+b+0.3)                              # p=sin(2π(x+y)+.3)
    return f
if __name__=="__main__":
    # 道具の確かめ：CCD の微分が sin で 6 次
    for N in (8,16,32):
        x=np.arange(N)/N; J=jets(N); print("tool CCD",N,np.abs(J[1]@np.sin(P2*x)*N-P2*np.cos(P2*x)).max(),flush=True)
    for label,geo,nph,Ns in (("full",full,1,(8,12,16,24)),("45deg c=.13",lambda N:band45(N,.13),2,(8,12,16))):
        for kind in ('xy','diag','x'):
            for q,nw in ((False,4),(True,4),(False,3)):
                out=[]
                for N in Ns:
                    e,null,spread,dimV=run(N,geo(N),nph,grad(kind),q,nw)
                    out.append(f"N={N} |a|={e:.2e} null {null} spread {spread:.0e} dimV {dimV}")
                print(f"{label} p={kind} Q={q} W{nw}: "+" | ".join(out),flush=True)
