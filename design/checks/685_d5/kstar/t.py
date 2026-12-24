import numpy as np
gx,gw=np.polynomial.legendre.leggauss(10)
def bs(x,d,p=5):   # centred B-spline derivative d
    from math import comb,factorial
    s=0
    for k in range(p+2): s=s+(-1)**k*comb(p+1,k)*np.where(x+(p+1)/2-k>0,(np.maximum(x+(p+1)/2-k,0))**(p-d),0)
    return s/factorial(p-d)
def run(N,shift=.5):
    # nodes at integers; panels half cells
    pts=np.concatenate([(k+.5)/2+gx/4 for k in range(2*N)]); w=np.tile(gw/4,2*N)
    D=lambda sh:(pts[:,None]-np.arange(N)[None]-sh+N/2)%N-N/2
    B=bs(D(0),0);B1=bs(D(0),1);M=bs(D(shift),0)
    th=2*np.pi*np.arange(N)/N
    # resample to equal chord param: iterate arclength
    T=np.linspace(0,2*np.pi,20001);r=lambda t:1+.15*np.cos(2*t)+.05*np.cos(3*t+1)
    P=np.array([r(T)*np.cos(T),r(T)*np.sin(T)]).T;s=np.r_[0,np.cumsum(np.hypot(*np.diff(P,axis=0).T))]
    t=np.interp(np.arange(N)/N*s[-1],s,T);X=np.array([r(t)*np.cos(t),r(t)*np.sin(t)]).T
    I=bs((np.arange(N)[:,None]-np.arange(N)[None]+N/2)%N-N/2,0);c=np.linalg.solve(I,X)
    x=B@c;x1=B1@c;ell=np.hypot(*x1.T);nn=np.array([x1[:,1],-x1[:,0]]).T   # n ds
    A=np.zeros((2*N,2*N));dM=M-np.roll(M,-1,1)
    for k in(0,1):
        A[:N,k*N:(k+1)*N]=(B*(w*nn[:,k])[:,None]).T@B
        A[N,k*N:(k+1)*N]=(w*x1[:,k])@B
        A[N+1:,k*N:(k+1)*N]=((dM*(w*x1[:,k])[:,None]).T@B1)[:N-1]
    g=np.concatenate([(w*x1[:,k]/ell)@B1 for k in(0,1)])
    def rhs(v): return np.r_[B.T@(w*(v*nn).sum(1)),(w*(v*x1).sum(1)).sum(),np.zeros(N-1)]
    return dict(N=N,A=A,g=g,rhs=rhs,x=x,x1=x1,nn=nn,w=w,B=B,ell=ell,c=c)
def rep(o,name):
    N=o['N'];A=o['A'];g=o['g'];print('--',name,N,'cond(row-scaled) %.1e'%np.linalg.cond(A/abs(A).max(1)[:,None]))
    Ai=np.linalg.inv(A);e=np.zeros_like(o['x']);e[:,0]=1
    v=np.array([np.cos(2*o['x'][:,0])*np.cos(o['x'][:,1]*1.5)*1.5,2*np.sin(2*o['x'][:,0])*np.sin(1.5*o['x'][:,1])]).T # (psi_y,-psi_x), psi=cos2x sin1.5y
    ec=np.r_[np.ones(N),np.zeros(N)];an=np.concatenate([o['B'].T@(o['w']*o['nn'][:,k]) for k in(0,1)])
    ke=Ai@o['rhs'](e);kv=Ai@o['rhs'](v)
    print('P1 Ke-e %.1e area %.1e force %.1e'%(abs(ke-ec).max(),abs(an@kv)/(abs(an)@abs(kv)),abs(g@ke)/abs(g).sum()))
    m=Ai.T@g; print('beta %.1e  q %.1e a mean %.3f'%(m[N],abs(m[N+1:]).max(),m[:N].mean()))
    j0=N//3;X1=o['c'][(j0+1)%N]-o['c'][j0-1];t=X1/np.hypot(*X1)
    dist=lambda i:(i-j0+N//2)%N-N//2
    for nm,d in(('normal',np.array([t[1],-t[0]])),('tangent',t)):
        dg=np.zeros(2*N);dg[j0]=d[0];dg[N+j0]=d[1];dm=Ai.T@dg;a=abs(dm[:N]);q=abs(np.cumsum(np.r_[dm[N+1:],0]*1.)) 
        q=np.r_[dm[N+1:],0];Q=q-np.roll(q,1);Q=abs(Q)      # coefficients of mu_m in Q
        k=np.arange(4,17);env=np.array([a[(j0+i)%N] for i in k]);
        print(nm,'a rate(4..16) %.3f'%np.exp(np.polyfit(k,np.log(env),1)[0]),'a far/near %.1e'%(np.median(a[abs(dist(np.arange(N)))>N//3])/a.max()),'Q far/near %.1e'%(np.median(Q[abs(dist(np.arange(N)))>N//3])/Q.max()))
    # window: output node i keeps input v only within W nodes
    pt=np.concatenate([np.full(10,(k+.5)/2) for k in range(2*N)])
    for W in(16,48):
        if 2*W+1>=N: continue
        def cut(u):
            out=np.zeros(2*N)
            for i in range(N):
                mk=abs((pt-i+N/2)%N-N/2)<=W; R=o['rhs'](u*mk[:,None]); out[i]=Ai[i]@R; out[N+i]=Ai[N+i]@R
            return out
        ce=cut(e);cv=cut(v)
        # projection of errors on normal/tangent at nodes
        print('cut W',W,'Ke-e %.2f'%abs(ce-ec).max(),'force(e) %.1e'%(abs(g@ce)/abs(g).sum()),'area %.1e'%(abs(an@cv)/(abs(an)@abs(kv))),'work %.1e'%(abs(g@(cv-kv))/abs(g@kv)))
for N in(96,192): rep(run(N),'shift .5')
rep(run(96,0.),'control shift 0')
