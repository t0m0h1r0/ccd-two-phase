import numpy as np, sys
from numpy.polynomial.legendre import leggauss, legval
g,w=leggauss(6); g=(g+1)/2; w=w/2
nu=.05
def setup(N):
    h=1/N; t=g
    B=np.array([(1-t)**3,3*t**3-6*t**2+4,-3*t**3+3*t**2+3*t+1,t**3])/6
    D=np.array([-3*(1-t)**2,9*t**2-12*t,-9*t**2+6*t+3,3*t**2])/6/h
    Ph=np.zeros((N*6,N)); Dh=np.zeros((N*6,N))
    for K in range(N):
        for a in range(4):
            Ph[K*6:K*6+6,(K+a-1)%N]+=B[a]; Dh[K*6:K*6+6,(K+a-1)%N]+=D[a]
    W=np.tile(w*h,N); M=Ph.T @ (W[:,None]*Ph); A=nu*Dh.T @ (W[:,None]*Dh)
    P=np.linalg.solve(M,Ph.T*W)
    tau=h*h; G=np.linalg.solve(M+tau/2*A,M-tau/2*A)
    x=((np.arange(N)[:,None]+g)*h).ravel()
    return h,Ph,Dh,M,P,G,x,int(round(1/tau))
def basis(m):
    xp=np.concatenate([(g+j)/3 for j in range(3)])*2-1; wp=np.tile(w,3)/3
    Q=np.array([legval(xp,np.eye(m+1)[k])*np.sqrt(2*k+1) for k in range(m+1)])
    return Q,wp
def Bapp(v,th,m):   # sum theta_K T_K v
    N=len(th); V=v.reshape(N,6); p=np.concatenate([np.roll(V,1,0),V,np.roll(V,-1,0)],1)
    Q,wp=basis(m); r=(p-(p*wp) @ Q.T @ Q)*th[:,None]
    return (np.roll(r[:,:6],-1,0)+r[:,6:12]+np.roll(r[:,12:],1,0)).ravel()
def run(N,case,s,seed=0):
    h,Ph,Dh,M,P,G,x,ns=setup(N); rng=np.random.default_rng(seed)
    c=P @ np.sin(2*np.pi*x+.3); f=Ph @ c; df=2*np.pi*np.cos(2*np.pi*(np.arange(N)+.5)*h+.3)
    X=np.zeros(N); Y=np.zeros(N); best=0; one=np.zeros(N); one[int(.3*N)]=1
    a=rng.uniform(-1,1,N)
    for n in range(ns):
        X=G @ X; v=Ph @ X
        if case in 'abc':
            if case=='b':
                Y=G @ Y; Y=Y-P @ Bapp(Ph @ Y+f,np.full(N,s),2); th=s*rng.uniform(0,2,N)
            else: th=s*(one if case=='c' else np.ones(N))
            X=X-P @ Bapp(v+f,th,2)
        elif case in 'de':
            X=X-P @ Bapp(v+f,s*(one if case=='e' else np.ones(N)),0)
        else:
            if case=='f': r=np.ones(N)
            elif case=='g': b=rng.uniform(-1,1,N); r=b-a; a=b
            else: r=rng.uniform(-1,1,N)
            q=s*r*h*df/3
            d=q+np.roll(q,1)+np.roll(q,-1)
            X=X+P @ np.repeat(d,6)
        Z=X-Y; best=max(best,Z @ M @ Z)
    return best**.5
if sys.argv[1]=='tools':
    N=16;x=setup(N)[6]; r=Bapp(x**2-x,np.eye(N)[7],2)
    print('T1',abs(r).max()); 
    for c in 'abcdefgh':
        e=run(16,c,1e-5); print(c,'T2',run(16,c,0.),'T3',e/run(16,c,5e-6))
else:
    for c in 'abcdefgh':
        E=np.array([np.mean([run(N,c,1e-5,k) for k in range(3 if c in 'bgh' else 1)]) for N in (16,32,64,128)])
        print(c,' '.join('%.3e'%e for e in E),'slopes',np.round(np.log2(E[:-1]/E[1:]),2),flush=True)
