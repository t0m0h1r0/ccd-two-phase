import numpy as np, sys
LAM={0:1,1:63,2:321,3:1023}
def lag(t):
    o=[]
    for k in range(6):
        v=1.
        for m in range(6):
            if m!=k: v*=(t-m)/(k-m)
        o.append(round(v))
    return o
LG={t:lag(t) for t in range(-3,9)}
dist=lambda j,l:0 if l<=j<=l+5 else (l-j if j<l else j-l-5)
def run(r,cx,cy,ph):
    M=int(r+14); rng=range(-M,M)          # cells; far cells are trivially full (H) / empty (L)
    a=np.arange(-M,M)[:,None];b=np.arange(-M,M)[None,:]
    fx=np.maximum(abs(a-cx),abs(a+1-cx));fy=np.maximum(abs(b-cy),abs(b+1-cy));far=np.hypot(fx,fy)
    nx=np.maximum(np.maximum(a-cx,cx-a-1),0);ny=np.maximum(np.maximum(b-cy,cy-b-1),0);near=np.hypot(nx,ny)
    if ph=='L': full=far<=r;act=near<r
    else: full=near>=r;act=far>r
    n=2*M
    def cov(A,i0,i1,k0,k1):   # node (i,j) true if any A in cells i+i0..i+i1, j+k0..j+k1
        P=np.zeros((n+1,n+1),int);P[1:,1:]=A.cumsum(0).cumsum(1);I=np.arange(n)
        l,h=np.clip(I+i0,0,n),np.clip(I+i1+1,0,n);u,v=np.clip(I+k0,0,n),np.clip(I+k1+1,0,n)
        return P[np.ix_(h,v)]-P[np.ix_(l,v)]-P[np.ix_(h,u)]+P[np.ix_(l,u)]>0
    inner=cov(full,-3,2,-3,2);node=cov(act,-3,2,-3,2)
    # edge h(i,j):(i,j)-(i+1,j): cells i-2..i+2, j-3..j+2 ; v similarly
    eh,ev=cov(full,-2,2,-3,2),cov(full,-3,2,-2,2);ah,av=cov(act,-2,2,-3,2),cov(act,-3,2,-2,2)
    ok6=np.zeros((n,n),bool)
    P=np.zeros((n+1,n+1),int);P[1:,1:]=inner.cumsum(0).cumsum(1)
    ok6[:n-5,:n-5]=(P[6:,6:]-P[:-6,6:]-P[6:,:-6]+P[:-6,:-6])==36
    memo={}
    def r0(i,j):
        if (i,j) in memo: return memo[i,j]
        if inner[i,j]: t=(i,j,{0:1},{0:1})
        else:
            best=None
            for lx in range(max(i-8,0),min(i+4,n-6)):
                for ly in range(max(j-8,0),min(j+4,n-6)):
                    dx,dy=dist(i,lx),dist(j,ly)
                    if not ok6[lx,ly]: continue
                    key=(LAM[dx]*LAM[dy],dx+dy,lx,ly)
                    if best is None or key<best: best=key
            if best is None: raise RuntimeError('no block')
            lx,ly=best[2:];t=(lx,ly,dict(enumerate(LG[i-lx])),dict(enumerate(LG[j-ly])))
        memo[i,j]=t;return t
    def tens(i,j):
        lx,ly,ex,ey=r0(i,j);return {(lx+p,ly+q):u*v for p,u in ex.items() for q,v in ey.items() if u*v}
    def mixed(i,j,h):
        d=dict(tens(*((i+1,j) if h else (i,j+1))))
        for k,v in tens(i,j).items(): d[k]=d.get(k,0)-v
        L={}
        for (x,y),v in d.items():
            if v: (L.setdefault(y,{}) if h else L.setdefault(x,{}))[x if h else y]=v
        E=eh if h else ev
        for c,w in L.items():
            ks=sorted(w);s=0
            for z in range(ks[0],ks[-1]):
                s+=w.get(z,0)
                if s and not (E[z,c] if h else E[c,z]): return True
            if s+w[ks[-1]]!=0: return True
        return False
    s=5;mh=np.zeros((n,n),bool);mv=mh.copy();no=0
    lost=0
    for i in range(s,n-s-1):
        for j in range(s,n-s-1):
            if ah[i,j] and not eh[i,j]: mh[i,j]=mixed(i,j,1);no+=1;lost+=inner[i,j]&inner[i+1,j]
            if av[i,j] and not ev[i,j]: mv[i,j]=mixed(i,j,0);no+=1;lost+=inner[i,j]&inner[i,j+1]
    # cell (a,b) reads h edges i=a-2..a+2, j=b-2..b+3 ; v edges i=a-2..a+3, j=b-2..b+2
    mc=np.zeros((n,n),bool)
    for p in range(-2,4):
        for q in range(-2,4):
            if p<=2: mc|=np.roll(mh,(-p,-q),(0,1))
            if q<=2: mc|=np.roll(mv,(-p,-q),(0,1))
    mc&=act
    c33=np.ones((n,n),bool)
    for p in(-1,0,1):
        for q in(-1,0,1): c33&=np.roll(full,(p,q),(0,1))
    core=np.zeros((n,n),bool);core[4:-4,4:-4]=1
    nb=act&~c33&core;cut=act&~full&core
    new=[]
    for sx,sy in((1,1),(1,-1),(-1,1),(-1,-1)):
        m=mc|np.roll(mc,(sx,0),(0,1))|np.roll(mc,(0,sy),(0,1))|np.roll(mc,(sx,sy),(0,1));new.append((m&nb).sum())
    newa=[(( mc|np.roll(mc,(sx,sy),(0,1)))&nb).sum() for sx,sy in((1,0),(-1,0),(0,1),(0,-1))]
    fm=(mc&full).sum()
    return dict(nb=nb.sum(),cut=cut.sum(),mixcut=(mc&cut).sum(),newd=np.mean(new),newax=np.mean(newa),fullmix=fm,edges=no,mixe=mh.sum()+mv.sum(),lost=lost)
# tool rows
for t in LG: assert sum(LG[t])==1 and sum(k*v for k,v in enumerate(LG[t]))==t
rg=np.random.default_rng(40)
for N in(24,48,72,128):
    T={}
    for c in range(3 if N==128 else 6):
        x,y=rg.random(2)
        for ph in 'LH':
            R=run(.25*N,x,y,ph);assert R['fullmix']==0
            T.setdefault(ph,[]).append(R)
    tot=0;mx=0;mi=0
    for ph in 'LH':
        A={k:np.mean([q[k] for q in T[ph]]) for k in T[ph][0]}
        f=[q['mixcut']/q['cut'] for q in T[ph]]
        print(N,ph,{k:round(float(v),1) for k,v in A.items()},'mix/cut %.2f..%.2f'%(min(f),max(f)))
        tot+=2*A['nb'];mi+=2*A['mixcut'];mx+=A['mixcut']+(2*A['newd']+2*A['newax'])/4
    print(N,'near pieces old+new %.0f = %.1fN; mixed own-cell only %.2f, with upwind(8dir mean) %.2f'%(tot,tot/N,mi/tot,mx/tot),flush=True)
