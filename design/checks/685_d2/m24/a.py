import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
rng=np.random.default_rng(1)
k=np.array([1,2,4,8,16,32,64.]);Ro=3.
q=Ro**(-2*k); So=np.pi*k*(1-q)/(1+q); Si=np.pi*k
print('A1',np.round(So/Si,4))
hs=np.array([.1,.05,.025]); r=So[0]/(hs*np.pi*1); print('A2',r,np.log2(r[1:]/r[:-1]))
def nP(BL,BH,rr):
    B=np.hstack([BL,-BH]);D=np.r_[np.ones(BL.shape[1]),np.full(BH.shape[1],rr)]
    U,s,V=np.linalg.svd(B,full_matrices=False);Q=V[s>s[0]*1e-15].T
    X=(Q/D[:,None])@np.linalg.solve(Q.T@(Q/D[:,None]),Q.T); return np.linalg.norm(X,2)
for eps in (0,1e-12):
    w=[]
    for _ in range(200):
        BL,BH=rng.normal(size=(4,12)),rng.normal(size=(4,12))
        a,b=[(nP(np.vstack([BL,0*BL[:1]+eps*rng.normal(size=12)*g1]),np.vstack([BH,eps*rng.normal(size=12)*g2]),1e8) if eps else nP(BL,BH,1e8)) for g1,g2 in [(10**rng.uniform(-2,0),1)]*2]
        w.append(a/nP(BL,BH,1e8))
    print('B',eps,max(w),np.median(w))
def betti(nodes,E1,E2,F,N):
    # nodes bool[N,N]; 辺・面も bool
    idx=-np.ones((N,N),int); idx[nodes]=np.arange(nodes.sum()); n=nodes.sum()
    if n==0: return (0,0,0)
    a,b=np.nonzero(E1); c,d=np.nonzero(E2)
    I=np.r_[idx[a,b],idx[c,d]];J=np.r_[idx[(a+1)%N,b],idx[c,(d+1)%N]]
    b0=connected_components(coo_matrix((np.ones(len(I)),(I,J)),shape=(n,n)),directed=False)[0]
    b2=int(F.all()); chi=n-len(I)+F.sum(); return (b0,b0+b2-int(chi),b2)
def orc(M,di,dj): # セルの集合 M の、台が当たる：cell(a,b) for a in di,b in dj（節点からのずれ）
    o=np.zeros_like(M)
    for a in di:
        for b in dj: o|=np.roll(M,(-a,-b),(0,1))
    return o
def cplx(full,part):
    R6=range(-3,3);R5=range(-2,3)
    fr=orc(full,R6,R6); s=np.roll
    nx=s(fr,-1,0);ny=s(fr,-1,1);nxy=s(nx,-1,1)
    E1=fr&nx&orc(part,R5,R6);E2=fr&ny&orc(part,R6,R5);F=fr&nx&ny&nxy&orc(part,R5,R5)
    return fr,E1,E2,F
bad={};L=33
for N in (32,48,64):
    h=1/N;cnt=[0,0];box=[0,0];ctl=[0,0];tot=0;ex=set()
    for t in range(60):
        cx,cy=rng.uniform(.5-h,.5+h,2);th=rng.uniform(0,np.pi);A,B=.3,.18
        g=(np.arange(N*(L-1))+0)/(N*(L-1)); X,Y=np.meshgrid(g,g,indexing='ij')
        u=(X-cx)*np.cos(th)+(Y-cy)*np.sin(th);v=-(X-cx)*np.sin(th)+(Y-cy)*np.cos(th)
        ins=(u/A)**2+(v/B)**2<1
        m=L-1; P=np.pad(ins,((0,1),(0,1)),mode='wrap')
        al=np.ones((N,N),bool);an=np.zeros((N,N),bool)
        W=np.lib.stride_tricks.sliding_window_view(P,(m+1,m+1))[::m,::m]
        al=W.all((2,3));an=W.any((2,3))
        for ph,(fu,pa) in enumerate([(al,an),(~an,~al)]):
            K=cplx(fu,pa);be=betti(*K,N);want=[(1,0,0),(1,2,0)][ph]
            if be!=want: cnt[ph]+=1;ex.add((ph,be))
            if N==64:
                for phi in rng.uniform(0,2*np.pi,6):
                    x0=cx+A*np.cos(phi)*np.cos(th)-B*np.sin(phi)*np.sin(th);y0=cy+A*np.cos(phi)*np.sin(th)+B*np.sin(phi)*np.cos(th)
                    a,b=np.cos(phi)/A,np.sin(phi)/B;nr=np.array([a*np.cos(th)-b*np.sin(th),a*np.sin(th)+b*np.cos(th)])*(1 if ph==0 else -1)
                    ax=int(abs(nr[1])>abs(nr[0]));sg=int(np.sign(nr[ax]))
                    c=[int(round(x0*N)),int(round(y0*N))]
                    for dep,res in ((16,box),(2,ctl)):
                        # 奥 = -sg 方向
                        rg=[None,None];rg[1-ax]=np.arange(c[1-ax]-6,c[1-ax]+7)
                        rg[ax]=np.arange(c[ax]-dep,c[ax]+9) if sg>0 else np.arange(c[ax]-8,c[ax]+dep+1)
                        n1,n2=len(rg[0]),len(rg[1]);M=40
                        Z=[]
                        for q0,k_ in enumerate(K):
                            z=np.zeros((M,M),bool);sub=k_[np.ix_(rg[0]%N,rg[1]%N)].copy()
                            if q0 in(1,3): sub[-1,:]=False
                            if q0 in(2,3): sub[:,-1]=False
                            z[1:n1+1,1:n2+1]=sub;Z.append(z)
                        if betti(*Z,M)!=(1,0,0): res[ph]+=1
                    tot+=1
    print('C',N,'外れ 内/外',cnt,ex,'箱',box,'対照',ctl,'箱の数',tot)
