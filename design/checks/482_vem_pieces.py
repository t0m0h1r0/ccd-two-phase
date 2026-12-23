"""研究 #482 B 7976324754：小片ごとに「辺ごとに法線の跡が定数の調和な勾配の場」（k−1 次元）を置き、辺ごとの定数の乗数で繋ぐ形（C）。
力積の零の次元・増幅・∇p の射影の応答を、平らな帯の例で確かめる。質量は流れ関数の P1 有限要素（扇形の細分 m）で、エネルギーの上から。
小片は 482_cut_piece_3comp.py の pieces（周期の箱、セル∩相の凸多角形）。CREST の方式ではない。"""
import numpy as np, importlib.util
s=importlib.util.spec_from_file_location("g",__file__.replace("482_vem_pieces","482_cut_piece_3comp")); g=importlib.util.module_from_spec(s); s.loader.exec_module(g)
def mass(P,m):
    """凸多角形 P（頂点の列）。流束の基底 q_j=δ_j−δ_{k−1}（辺の流束の積分）の調和な場の L2 の内積"""
    k=len(P); c=P.mean(axis=0); ids={}; pts=[]; tris=[]
    def node(key,x):
        if key not in ids: ids[key]=len(pts); pts.append(x)
        return ids[key]
    bnd={}
    for e in range(k):
        a,b=P[e],P[(e+1)%k]
        def nid(i,j):           # c + i/m (a−c) + j/m (b−c)
            x=c+(a-c)*i/m+(b-c)*j/m
            if i==0 and j==0: return node(('c',),x)
            if j==0: return node(('s',e,i),x)
            if i==0: return node(('s',(e+1)%k,j),x)
            n=node(('e',e,j) if i+j==m else ('f',e,i,j),x)
            if i+j==m: bnd[n]=(e,j/m)
            return n
        for v,t in ((e,0.0),((e+1)%k,0.0)): pass
        for i in range(m):
            for j in range(m-i):
                tris.append((nid(i,j),nid(i+1,j),nid(i,j+1)))
                if i+j<m-1: tris.append((nid(i+1,j),nid(i+1,j+1),nid(i,j+1)))
        bnd[ids[('s',e,m)]]=(e,0.0)
    X=np.array(pts); n=len(X); K=np.zeros((n,n))
    for t in tris:
        x=X[list(t)]; B=np.array([x[1]-x[0],x[2]-x[0]]).T; det=np.linalg.det(B)
        G=np.linalg.solve(B.T,np.array([[-1,1,0],[-1,0,1]],float))
        K[np.ix_(t,t)]+=abs(det)/2*(G.T@G)
    Q=np.vstack([np.eye(k-1),-np.ones((1,k-1))])          # 辺の流束（外向き）
    cum=np.vstack([np.zeros(k-1),np.cumsum(Q,axis=0)])    # 頂点の ψ
    bn=list(bnd); inn=[i for i in range(n) if i not in bnd]
    Psi=np.zeros((n,k-1))
    for i in bn:
        e,t=bnd[i]; Psi[i]=cum[e]+t*Q[e]
    Psi[inn]=-np.linalg.solve(K[np.ix_(inn,inn)],K[np.ix_(inn,bn)]@Psi[bn])
    return Psi.T@K@Psi, Q
def run(N,geo,m,p=None):
    h=1/N; pcs=g.pieces(N,*geo(h)); edges={}; L=[]; mids=[]; blocks=[]; ks=[]
    for i,j,ph,poly in pcs:
        P=np.array([x for x,_ in poly]); lab=[l for _,l in poly]
        M,Q=mass(P,m); ks.append(len(P))
        rows=[]
        for e,l in enumerate(lab):
            a,b=P[e],P[(e+1)%len(P)]; mid=(a+b)/2; ln=np.linalg.norm(b-a)
            if isinstance(l,tuple): key=('a',i,j,l[1],l[2])
            else:
                ax=0 if l in 'EW' else 1; fi,fj=i,j
                if l=='W': fi=(i-1)%N
                if l=='S': fj=(j-1)%N
                key=('f',ax,fi,fj,ph,int(round((mid[1-ax]-(j if ax==0 else i)*h)/h*1e7)))
            if key not in edges: edges[key]=len(edges); L.append(ln); mids.append((a,b))
            rows.append(edges[key])
        blocks.append((M,Q,rows))
    E=len(edges); L=np.array(L); n=sum(len(b[0]) for b in blocks)
    T=np.zeros((E,n)); o=0                                  # T = M^{-1/2} B^T の転置
    for M,Q,rows in blocks:
        ew,ev=np.linalg.eigh(M); W=ev/np.sqrt(ew); d=len(M)
        np.add.at(T,(rows,slice(o,o+d)),Q@W); o+=d
    D=np.sqrt(L*h)
    U,sv,Vt=np.linalg.svd(T/D[:,None],full_matrices=False); r=int((sv>1e-9*sv[0]).sum())
    X=U[:,:r]/sv[:r]                                        # μ = D λ の感度
    one=D/np.linalg.norm(D); X=X-np.outer(one,one@X)
    C=np.linalg.svd(X,compute_uv=False)[0]; lam=np.linalg.norm(X,axis=1)/D
    acc=None
    if p is not None:
        t=(g.T)
        pb=np.array([np.dot(g.W,p(a[0]+(b[0]-a[0])*t,a[1]+(b[1]-a[1])*t)) for a,b in mids])   # 辺の平均の p
        z=T.T@pb; Ur,s2,V2=np.linalg.svd(T,full_matrices=False); R=V2[:int((s2>1e-9*s2[0]).sum())]
        acc=np.linalg.norm(z-R.T@(R@z))
    return dict(pieces=len(pcs),kmax=max(ks),null=E-r,C=C,traction=lam.max()*h,impulse=(lam*L).max(),acc=acc)
if __name__=="__main__":
    P2=2*np.pi; p=lambda x,y: np.sin(P2*x)*np.sin(P2*y)+np.cos(P2*(x+2*y))
    geos=[("control",lambda h:((0,1),0.0,0.5,0.5)),("45 c=.13",lambda h:((-1,1),.13*h,.5,1.0)),("45 c=.5",lambda h:((-1,1),.5*h,.5,1.0))]
    geos+=[("45 corner c=.001",lambda h:((-1,1),.001*h,.5,1.0))]
    for eps in (0.1,0.01,0.001):
        geos+=[(f"grid strip eps={eps}",lambda h,e=eps:((0,1),.25+.3*h,e*h,1.0)),
               (f"45 strip eps={eps}",lambda h,e=eps:((-1,1),.13*h,e*h,1.0)),
               (f"slope1/2 strip eps={eps}",lambda h,e=eps:((-1,2),.13*h,e*h,1.0))]
    # 道具の確かめ：正方形の k−1=3 次元は (1,0),(0,1),(x,−y)。流束 (+,−,+,−) の場の内積の解析値は 2/3
    sq=np.array([[0,0],[1,0],[1,1],[0,1]],float)
    for m in (4,8,16):
        M,Q=mass(sq,m); q=np.array([1.,-1,1,-1]); c=np.linalg.lstsq(Q,q,rcond=None)[0]
        print("tool square m",m,c@M@c,"exact",2/3,flush=True)
    for label,f in geos:
        for N in (8,16,32):
            r=run(N,f,6,p)
            print(f"{label} N={N}: pieces {r['pieces']} kmax {r['kmax']} null {r['null']} C {r['C']:.3g} traction*h {r['traction']:.3g} impulse {r['impulse']:.3g} |a| {r['acc']:.1e}",flush=True)
    print("mass refinement (45 strip eps=.01, N=8):",[round(float(run(8,dict(geos)["45 strip eps=0.01"],m)['C']),4) for m in (4,6,12)])
    print("mass refinement (slope1/2 strip eps=.001, N=8):",[round(float(run(8,dict(geos)["slope1/2 strip eps=0.001"],m)['C']),4) for m in (4,6,12)])
