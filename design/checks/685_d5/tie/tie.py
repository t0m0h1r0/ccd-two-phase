import numpy as np, sys, time
from fractions import Fraction as Fr
J={0:(Fr(48,90),0,Fr(-9,10)),1:(Fr(20,90),Fr(-2,5),Fr(4,15)),2:(Fr(1,90),Fr(-1,20),Fr(11,60)),3:(0,0,0)}
def jet(i): a=J[abs(i)]; return (a[0],a[1]*(1 if i>0 else -1),a[2])
B=[[1,0,0,-10,15,-6],[0,1,0,-6,8,-3],[0,0,Fr(1,2),Fr(-3,2),Fr(3,2),Fr(-1,2)],[0,0,0,10,-15,6],[0,0,0,-4,7,-3],[0,0,0,Fr(1,2),-1,Fr(1,2)]]
PC={i:[sum(Fr(v)*B[r][c] for r,v in enumerate(jet(i)+jet(i+1))) for c in range(6)] for i in range(-3,3)}
def md(f,p): f=Fr(f); return f.numerator%p*pow(f.denominator,-1,p)%p
def mm(A,B,p): # exact modular product, p<2^31
    lo=(A&0x7fff)@B%p if A.shape[1]<2**16 else None; hi=(A>>15)@B%p; return (lo+hi*32768)%p
import ctypes
_L=ctypes.CDLL(__import__('os').path.dirname(__import__('os').path.abspath(__file__))+'/elim.so'); _L.elim.restype=ctypes.c_long
_L.elim.argtypes=[ctypes.c_void_p]+[ctypes.c_long]*3+[ctypes.c_uint64]
def elim(M,p,ncol):
    if M.size==0: return 0,M
    assert M.flags.c_contiguous and M.dtype==np.int64; r=_L.elim(M.ctypes.data,M.shape[0],M.shape[1],ncol,p); assert M.min()>=0 and M.max()<p; return r,M[r:]
LAM=[1,63,321,1023]
def lag(t): # extrapolate from 0..5 to integer t
    w=[]
    for i in range(6):
        v=Fr(1)
        for j in range(6):
            if j!=i: v*=Fr(t-j,i-j)
        w.append(v)
    return w
def setup(R,cx,cy,var):
    n=int(R)+5; cells={}
    for i in range(-n,n):
        for j in range(-n,n):
            dx=[i-cx,i+1-cx]; dy=[j-cy,j+1-cy]; far=max(a*a for a in dx)+max(b*b for b in dy)
            nx=0 if dx[0]<0<dx[1] else min(a*a for a in dx); ny=0 if dy[0]<0<dy[1] else min(b*b for b in dy)
            if far<=R*R: cells[i,j]='F'
            elif nx+ny<R*R: cells[i,j]='C'
    sup=lambda c:[(c[0]+a,c[1]+b) for a in range(-2,4) for b in range(-2,4)]
    inner=sorted({q for c,k in cells.items() if k=='F' for q in sup(c)}); I=set(inner); idx={q:k for k,q in enumerate(inner)}
    act=sorted({q for c in cells for q in sup(c)}); ext={}; blk={}
    for q in act:
        if q in I: ext[q]={idx[q]:Fr(1)}; blk[q]=None; continue
        best=None
        for ox in range(q[0]-8,q[0]+4):
            for oy in range(q[1]-8,q[1]+4):
                sx=max(ox-q[0],q[0]-ox-5,0); sy=max(oy-q[1],q[1]-oy-5,0)
                if sx>3 or sy>3 or not all((ox+a,oy+b) in I for a in range(6) for b in range(6)): continue
                dist=abs(2*q[0]-2*ox-5)+abs(2*q[1]-2*oy-5) if var=='A' else 0
                key=(LAM[sx]*LAM[sy],dist,ox,oy)
                if best is None or key<best: best=key
        assert best is not None,'no block'
        ox,oy=best[2:]; wx,wy=lag(q[0]-ox),lag(q[1]-oy); blk[q]=(ox,oy)
        ext[q]={idx[ox+a,oy+b]:wx[a]*wy[b] for a in range(6) for b in range(6) if wx[a]*wy[b]!=0}
    return cells,sup,idx,ext,blk
def area(c,R,cx,cy,m=400):
    x=(np.arange(m)+.5)/m; X,Y=np.meshgrid(c[0]+x-cx,c[1]+x-cy); return (X*X+Y*Y<R*R).mean()
def run(R,cx,cy,var,p,rng,npt=121,verbose=True,box=0):
    cells,sup,idx,ext,blk=setup(R,cx,cy,var)
    if box:
        cells={(i,j):'F' for i in range(box) for j in range(box)}; nod=sorted({q for c in cells for q in sup(c)}); idx={q:k for k,q in enumerate(nod)}; ext={q:{idx[q]:Fr(1)} for q in nod}; blk={q:None for q in nod}
    n=len(idx); pairs=set(); loc={}
    pc={i:[md(v,p) for v in PC[i]] for i in PC}
    for c in cells:
        T=np.zeros((36,n),np.int64)
        for k,q in enumerate(sup(c)):
            for a,v in ext[q].items(): T[k,a]=md(v,p)
        cols=np.flatnonzero(T.any(0)); loc[c]=(T[:,cols],cols); 
        for a in cols:
            for b in cols:
                if a<=b: pairs.add((a,b))
    pairs=sorted(pairs); pid=np.full((n,n),-1); 
    for k,(a,b) in enumerate(pairs): pid[a,b]=pid[b,a]=k
    F=[c for c in cells if cells[c]=='F']; C=[c for c in cells if cells[c]=='C']; m=len(pairs)
    def block(c):
        T,cols=loc[c]; X=rng.integers(1,p,(2,npt))
        def ev(t,s): # 6 shape values, derivs: node offset a in -2..3 at cell-local t -> piece index -a
            V=[];D=[]
            for a in range(-2,4):
                co=pc[-a]; v=np.zeros(npt,np.int64); d=v.copy()
                for e in reversed(range(6)): v=(v*t+co[e])%p
                for e in reversed(range(1,6)): d=(d*t+co[e]*e)%p
                V.append(v);D.append(d)
            return np.array(V),np.array(D)
        Vx,Dx=ev(X[0],0);Vy,Dy=ev(X[1],0)
        gx=(Dx[:,None]*Vy[None]%p).reshape(36,npt); gy=(Vx[:,None]*Dy[None]%p).reshape(36,npt)
        gx=mm(T.T.copy(),gx,p); gy=mm(T.T.copy(),gy,p); a,b=np.triu_indices(len(cols))
        f=(gx[a]*gx[b]%p+gy[a]*gy[b]%p)%p; f[a!=b]=f[a!=b]*2%p; return pid[cols[a],cols[b]],f
    d1=None
    k=min(m+20,len(F)*npt); MF=np.zeros((m,k),np.int64)
    for c in F:
        r,f=block(c)
        if d1 is None: d1=elim(f.copy(),p,npt)[0]
        MF[r]=(MF[r]+(mm(f,rng.integers(0,p,(npt,k)),p) if k<len(F)*npt else 0))%p
        if k==len(F)*npt: MF[r,F.index(c)*npt:(F.index(c)+1)*npt]=f
    MC=np.zeros((m,len(C)*npt),np.int64)
    for i,c in enumerate(C): r,f=block(c); MC[r,i*npt:(i+1)*npt]=f
    rF,rest=elim(np.hstack([MF,MC]),p,k); rest=rest[:,k:]
    if len(C): E,_=elim(rest.copy(),p,rest.shape[1]); 
    else: E=0
    e=rest[rest.any(1)]; out=[]
    if len(C): # compress to E rows
        e2=e.copy(); rr,_=elim(e2,p,e2.shape[1]); e=e2[:rr]
    for i,c in enumerate(C):
        o=np.r_[0:i*npt,(i+1)*npt:e.shape[1]]; ro=elim(np.ascontiguousarray(e[:,o]),p,len(o))[0] if len(e) else 0
        nb=len({blk[q] for q in sup(c)}-{None}); out.append((c,len(e)-ro,nb,area(c,R,cx,cy), all(blk[q] is not None for q in sup(c))))
    return dict(inner=n,F=len(F),C=len(C),pairs=m,rankF=rF,cell=d1,E=E,N=out)
if __name__=='__main__':
    P1,P2=2147483629,2147483587; t0=time.time()
    rng=np.random.default_rng(1)
    b=run(4.3,.1,.2,'A',P1,rng,box=3); print('T2 box: E',b['E'],'cell dim',b['cell'],'rank',b['rankF'],'of',b['pairs'])
    a=run(4.3,.31,.17,'A',P1,rng); a2=run(4.3,.31,.17,'A',P2,rng); print('T1 same',[a[k]==a2[k] for k in ('rankF','cell','E')],[x[1] for x in a['N']]==[x[1] for x in a2['N']]); print({k:v for k,v in a.items() if k!='N'},'%.0fs'%(time.time()-t0)); 
    for x in a['N']: print('  cell',x[0],'N_K',x[1],'blocks',x[2],'area %.4f'%x[3])
