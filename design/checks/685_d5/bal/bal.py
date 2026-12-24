import numpy as np
N=8;h=1/N;C=np.array([.47,.52]);R=.29;T=2*np.pi
def V0(x,y): # psi=sin(Tx)sin(Ty)/T+.3cos(T(x+y))/T ; V=(psi_y,-psi_x)
    a=.3*np.sin(T*(x+y)); return np.sin(T*x)*np.cos(T*y)-a, -np.cos(T*x)*np.sin(T*y)+a
g=np.linspace(0,1,401);X,Y=np.meshgrid(g,g);u,v=V0(X,Y);VM=np.sqrt(u*u+v*v).max();tau=.3*h/VM
def flow(x,y,s,n=6):
    d=s/n
    for _ in range(n):
        a,b=V0(x,y);c,e=V0(x+d/2*a,y+d/2*b);f,q=V0(x+d/2*c,y+d/2*e);r,w=V0(x+d*f,y+d*q)
        x,y=x+d/6*(a+2*c+2*f+r),y+d/6*(b+2*e+2*q+w)
    return x,y
ins=lambda x,y:(x-C[0])**2+(y-C[1])**2<R*R
cell=lambda x,y:np.clip((x*N).astype(int),0,N-1)*N+np.clip((y*N).astype(int),0,N-1)
yn=lambda x,y:np.array([1+np.sin(T*x)*np.cos(T*y)+.5*x*y,.4+np.cos(T*(x-y))])
A=lambda x,y:np.array([3*np.cos(T*y)+x,2*np.sin(T*(x+2*y))])
bc=lambda i,w=None:np.bincount(i,w,minlength=N*N)
rng=np.random.default_rng(3)
P=rng.random((40000,2)); P=P[ins(*P.T)]          # 材料の点の候補（旧）
Q0=rng.random((40000,2)); bx,by=flow(*Q0.T,-tau); ok=ins(bx,by); Q=Q0[ok];Qb=np.c_[bx,by][ok]
def pick(ids,k=5): return np.concatenate([np.flatnonzero(ids==c)[:k] for c in range(N*N)])
po=pick(cell(*P.T));P=P[po];qo=pick(cell(*Q.T));Q=Q[qo];Qb=Qb[qo]
def go(M):
    m=(np.arange(M)+.5)/M;X,Y=np.meshgrid(m,m,indexing='ij');X,Y=X.ravel(),Y.ravel();k=ins(X,Y);X,Y=X[k],Y[k];dA=1/M**2
    o=cell(X,Y);n=cell(*flow(X,Y,tau)); S=bc(o)*dA;Sn=bc(n)*dA
    L=np.bincount(o*N*N+n,minlength=N**4).reshape(N*N,N*N)*dA
    a,b=yn(X,Y),A(X,Y); io=cell(*P.T); inn=cell(*Q.T)
    rw=lambda ids,S:(S/np.maximum(bc(ids),1))[ids]*1.
    wo=rw(io,S)*(1+0*io);wn=rw(inn,Sn)
    dv=lambda q,s:np.where(s>0,q/np.where(s>0,s,1),0)
    e=lambda f,F:np.array([dv(bc(io,wo*f[i])-bc(o,F[i])*dA,S) for i in(0,1)])
    ey,eA=e(yn(*P.T),a),e(A(*P.T),b); ez=ey+tau*eA
    z=yn(*Qb.T)+tau*A(*Qb.T); Z=a+tau*b
    en=np.array([dv(bc(inn,wn*z[i])-bc(n,Z[i])*dA,Sn) for i in(0,1)])
    c=np.array([dv(L.T@ez[i],Sn) for i in(0,1)])-en
    new=np.array([bc(inn,wn*(z[i]+c[i][inn])) for i in(0,1)]);new0=np.array([bc(inn,wn*z[i]) for i in(0,1)])
    old=np.array([bc(io,wo*yn(*P.T)[i]) for i in(0,1)])
    imp=tau*np.array([bc(n,b[i]+eA[i][o])*dA for i in(0,1)])
    # 流束
    nt=M//8;t=(np.arange(nt)+.5)/nt*tau;pp=(np.arange(M//2)+.5)/(M//2);dl=2/M;dt=tau/nt
    net=np.zeros((2,N*N));net0=net.copy();rat=0;D=max(np.abs(a+ey[:,o]).max(),1e-9);D=np.sqrt(((a+ey[:,o])**2).sum(0)).max()
    seg=(pp*N).astype(int)
    for ax in(0,1):
        for j in range(1,N):
            fl=np.zeros((2,N));fl0=fl.copy();wet=np.zeros(N)
            fx=np.full_like(pp,j*h);xy=(fx,pp) if ax==0 else (pp,fx);vn=V0(*xy)[ax]
            for s in t:
                bx,by=flow(*xy,-s,4);k=ins(bx,by)
                if not k.any(): continue
                q=yn(bx[k],by[k]);E=ey[:,cell(bx[k],by[k])];w=vn[k]*dl*dt
                for i in(0,1): fl[i]+=np.bincount(seg[k],w*(q[i]+E[i]),minlength=N);fl0[i]+=np.bincount(seg[k],w*q[i],minlength=N)
                wet+=np.bincount(seg[k],minlength=N)
            r=np.arange(N);lo=(j-1)*N+r if ax==0 else r*N+j-1;hi=j*N+r if ax==0 else r*N+j
            net[:,lo]-=fl;net[:,hi]+=fl;net0[:,lo]-=fl0;net0[:,hi]+=fl0
            k=wet>=20
            if k.any(): rat=max(rat,(np.sqrt((fl**2).sum(0))[k]/(VM*D*wet[k]*dl*dt)).max())
    sc=h*h*np.abs(Z).max();f=lambda r:np.abs(r).max()/sc
    return f(new-old-net-imp),f(new-old-net0-imp),f(new0-old-net-imp),rat,np.abs(ez).max(),S[S>0].min()/h**2
for M in(400,800,1600): print(M,*['%.3e'%q for q in go(M)],flush=True)
