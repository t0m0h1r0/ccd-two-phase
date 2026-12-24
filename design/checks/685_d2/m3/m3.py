import os
os.environ['OMP_NUM_THREADS']='1';os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl
from collections import defaultdict
def mesh(N,cx,cy,R):
    """[0,1]^2 を N^2 セルに割り、円の弦で切る。頂点・小片（反時計回り、相 0=内 1=外、セル番号）"""
    h=1/N; V=[];key={}
    def vid(x,y,k=None):
        k=k if k is not None else('n',round(x*N),round(y*N))
        if k not in key: key[k]=len(V);V.append((x,y))
        return key[k]
    pts=[]
    for j in range(N+1):
        for ax in (0,1):
            c=(cx,cy)[ax];d=j*h-c
            if abs(d)<R:
                w=np.sqrt((R-d)*(R+d))
                for s in (1,-1):
                    o=(cy,cx)[ax]+s*w; p=(j*h,o) if ax==0 else (o,j*h)
                    pts.append((np.arctan2(p[1]-cy,p[0]-cx),p,('c',ax,j,s)))
    for m,(a,b) in enumerate(((1,0),(0,1),(-1,0),(0,-1))): pts.append((np.arctan2(b,a),(cx+R*a,cy+R*b),('x',m)))
    cu=[p for _,p,k in pts if k[0]=='c']; pts=[t for t in pts if t[2][0]=='c' or min(np.hypot(t[1][0]-q[0],t[1][1]-q[1]) for q in cu)>1e-12]
    pts.sort(key=lambda t:t[0]); cid=[vid(*p,k) for _,p,k in pts]; ck=[k for *_,k in pts]
    online=defaultdict(list)                       # 格子の線の上の切れ目
    for i,k in zip(cid,ck):
        if k[0]=='c': online[(k[1],k[2])].append(i)
    adj=defaultdict(set)                           # 向きつきの辺
    def add(a,b): adj[a].add(b);adj[b].add(a)
    for ax in (0,1):
        for j in range(N+1):
            L=[(i*h,vid(*((j*h,i*h) if ax==0 else (i*h,j*h)))) for i in range(N+1)]+[(V[i][1-ax],i) for i in online[(ax,j)]]
            L.sort()
            for (_,a),(_,b) in zip(L[:-1],L[1:]): add(a,b)
    arcs=set()
    for a,b in zip(cid,cid[1:]+cid[:1]): add(a,b);arcs.add(frozenset((a,b)))
    X=np.array(V); 
    order={a:sorted(adj[a],key=lambda b:np.arctan2(X[b][1]-X[a][1],X[b][0]-X[a][0])) for a in adj}
    seen=set();P=[]
    for a in adj:
        for b in adj[a]:
            if (a,b) in seen: continue
            f=[];u,v=a,b
            while (u,v) not in seen:
                seen.add((u,v));f.append(u);o=order[v];w=o[(o.index(u)-1)%len(o)];u,v=v,w
            x=X[f];A=.5*np.sum(x[:,0]*np.roll(x[:,1],-1)-np.roll(x[:,0],-1)*x[:,1])
            if A>0: P.append(f)
    return h,X,P,arcs,key
class Mod:
    def __init__(s,N,cx,cy,R,eta=24.):
        s.h,s.X,s.P,s.arcs,s.key=mesh(N,cx,cy,R);s.N=N;X=s.X;h=s.h
        s.tri=[];s.T=defaultdict(list);s.cell=[];off=0;s.off=[]
        for k,f in enumerate(s.P):
            c=X[f].mean(0);s.cell.append(tuple(np.floor(c/h+1e-9).astype(int)));s.off.append(off)
            n=len(f)
            for i in range(n):
                a,b=f[i],f[(i+1)%n];xa,xb=X[a],X[b];D=np.array([xb-xa,c-xa]);A=.5*np.linalg.det(D)
                Gi=np.linalg.inv(D) # grad = Gi @ (psi_b-psi_a, psi_c-psi_a)
                g=np.zeros((2,n));g[:,i]-=Gi[:,0]+Gi[:,1];g[:,(i+1)%n]+=Gi[:,0];g[:,:]+=Gi[:,1:2]/n
                v=np.array([g[1],-g[0]])         # 速度 = curl psi（小片の n 個の未知）
                s.tri.append((k,i,A,(xa+xb+c)/3,v))
            off+=n
        s.nb=off;s.dof=np.concatenate([np.array(f) for f in s.P]);nv=len(X)
        s.J=sp.csr_matrix((np.ones(off),(np.arange(off),s.dof)),(off,nv))
        tidx={(k,i):t for t,(k,i,*_) in enumerate(s.tri)};s.tidx=tidx
        E=defaultdict(list)
        for k,f in enumerate(s.P):
            for i in range(len(f)): E[frozenset((f[i],f[(i+1)%len(f)]))].append((k,i))
        s.E=list(E);s.Es=E
        rows=[];s.flen=[];s.ft=[]
        def jump(t1,t2,tv):
            r=defaultdict(float)
            for t,sg in ((t1,1),(t2,-1)):
                if t is None: continue
                k,i,A,c,v=s.tri[t];w=tv @ v
                for q in range(len(s.P[k])): r[s.off[k]+q]+=sg*w[q]
            return r
        for e in s.E:
            a,b=sorted(e);d=X[b]-X[a];l=np.linalg.norm(d);q=E[e]
            rows.append(jump(tidx[q[0]],tidx[q[1]] if len(q)>1 else None,d/l));s.flen.append(l);s.ft.append(('e',e))
        for k,f in enumerate(s.P):
            c=X[f].mean(0)
            for i in range(len(f)):
                d=c-X[f[i]];l=np.linalg.norm(d);rows.append(jump(tidx[(k,i)],tidx[(k,(i-1)%len(f))],d/l));s.flen.append(l);s.ft.append(('f',k,i))
        I=[];JJ=[];D=[]
        for r,m in enumerate(rows):
            for c,v in m.items(): I.append(r);JJ.append(c);D.append(v)
        s.B=sp.csr_matrix((D,(I,JJ)),(len(rows),off));s.flen=np.array(s.flen);s.eta=eta
        s.elen=s.flen[:len(s.E)]
        s.bd=np.array([i for i,x in enumerate(X) if min(x[0],x[1],1-x[0],1-x[1])<1e-12])
    def solve(s,bf,g):
        """bf: 三角ごとの加速度 (nt,2)、g: 面ごとの接線の力（単位長さ）"""
        r=np.zeros(s.nb)
        for (k,i,A,c,v),b in zip(s.tri,bf): r[s.off[k]:s.off[k]+v.shape[1]]+=A*(b @ v)
        W=sp.diags(s.flen);BJ=s.B @ s.J;K=(s.eta/s.h)*(BJ.T @ W @ BJ);F=-(s.J.T @ r+BJ.T @ (s.flen*g))
        fr=np.setdiff1d(np.arange(len(s.X)),s.bd);d=1/np.sqrt(K.diagonal()[fr]);D=sp.diags(d)
        Ks=(D @ K[fr][:,fr] @ D).tocsc();lu=sl.splu(Ks);y=lu.solve(d*F[fr])
        for _ in range(3): y+=lu.solve(d*F[fr]-Ks @ y)
        psi=np.zeros(len(s.X));psi[fr]=d*y
        dt=s.eta/s.h*(BJ @ psi)+g
        res=r+s.B.T @ (s.flen*dt)                   # 割れた頂点の試しへの残り = Σ_e p_e (Δψ)
        # 小片 k の頂点 i: 前の辺 (i-1,i) の Δψ=+1、次の辺 (i,i+1) の Δψ=-1。外向き流束 = ψ_b-ψ_a
        eid={e:m for m,e in enumerate(s.E)};I=[];JJ=[];Dv=[]
        for k,f in enumerate(s.P):
            n=len(f)
            for i in range(n):
                q=s.off[k]+i
                I+=[q,q];JJ+=[eid[frozenset((f[i-1],f[i]))],eid[frozenset((f[i],f[(i+1)%n]))]];Dv+=[1.,-1.]
        C=sp.csr_matrix((Dv,(I,JJ)),(s.nb,len(s.E)))
        L=(C.T @ C).tolil();L[0,0]+=1;L=L.tocsc();lu=sl.splu(L);p=lu.solve(-C.T @ res)
        for _ in range(2): p+=lu.solve(-C.T @ (res+C @ p))
        s.C=C;s.eid=eid;s.res=res
        return psi,dt,p,np.abs(res+C @ p).max()/max(np.abs(res).max(),1e-300)
    def read(s,bf,dt,p):
        X=s.X;h=s.h;area=np.zeros(len(s.P));bt=np.zeros(len(s.P))
        for (k,i,A,c,v),b in zip(s.tri,bf): area[k]+=A;bt[k]+=A*(b @ b)
        est=[max((s.eid[frozenset((f[i],f[(i+1)%len(f)]))] for i in range(len(f))),key=lambda e:s.elen[e]) for f in s.P]
        main={}
        for k,c in enumerate(s.cell):
            if c not in main or area[k]>area[main[c]]: main[c]=k
        P=np.array([p[est[main[c]]] for c in main]);P0=P.mean();p=p-P0;P-=P0
        z2=bt.sum()+h*np.sum(s.flen*dt**2)
        fe=s.elen*p
        # 局所の総量 R_K = ∫_K|b| + Σ_面∫|dt|
        RK=np.sqrt(area*bt)
        for m,t in enumerate(s.ft):
            if t[0]=='f': RK[t[1]]+=s.flen[m]*abs(dt[m])
            else:
                for k,_ in s.Es[t[1]]: RK[k]+=s.flen[m]*abs(dt[m])
        loc=0
        for k,f in enumerate(s.P):
            mk=main[s.cell[k]];Pq=p[est[mk]]
            for i in range(len(f)):
                e=s.eid[frozenset((f[i],f[(i+1)%len(f)]))];loc=max(loc,(abs(fe[e])-s.elen[e]*abs(Pq))/(RK[k]+(RK[mk] if mk!=k else 0)))
        return h*h*np.sum(P**2)/z2,np.sum(fe**2)/z2,loc,p,np.abs(p).max()/np.sqrt(z2)
if __name__=='__main__':
    rng=np.random.default_rng(3)
    m=Mod(8,.51,.487,.27);nt=len(m.tri);nf=len(m.flen)
    print('小片の面積の和',sum(t[2] for t in m.tri),'最小の三角',min(t[2] for t in m.tri),'小片',len(m.P))
    psi,dt,p,c=m.solve(rng.standard_normal((nt,2)),rng.standard_normal(nf));print('T1 閉路の整合',c)
    psi,dt,p,c=m.solve(np.zeros((nt,2)),np.zeros(nf));print('T2',abs(psi).max(),abs(p).max())
    psi,dt,p,c=m.solve(np.tile([1.,2.],(nt,1)),np.zeros(nf));mid=np.array([m.X[list(e)].mean(0) @ [1.,2.] for e in m.E]);q=p+mid;q2=p-mid
    print('T3 u',abs(psi).max(),'p の外れ',min(np.ptp(q),np.ptp(q2)))
