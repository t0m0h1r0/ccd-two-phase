import numpy as np
def count(dfun,P,h,T=1.0,ch=400):
    t=np.arange(0,T+h*h/2,h*h); S=Z=0
    for i in range(0,len(P),ch):
        d=dfun(P[i:i+ch,0][:,None],P[i:i+ch,1][:,None],t[None,:])
        S+=int((abs(d)<=h**4*(1+1e-6)+1e-14).sum()); s=d>0; Z+=int((s[:,1:]!=s[:,:-1]).sum())
    return S,Z
def grid(N): g=np.arange(N+1)/N; return np.stack(np.meshgrid(g,g,indexing='ij'),-1).reshape(-1,2)
def sl(h,v): return np.round(np.diff(np.log(v))/np.diff(np.log(h)),3), round(np.polyfit(np.log(h),np.log(v),1)[0],3)
for nm,c0 in (('A 乗らない',(0.3517,0.4931)),('A 乗る',(0.375,0.5))):
    r=[]
    for N in (24,48,96):
        S,Z=count(lambda x,y,t:np.hypot(x-c0[0]-.25*t,y-c0[1])-.25 if False else np.hypot(x-c0[0]-.3*t,y-c0[1])-.25,grid(N),1/N); r.append((S+Z)/N**2); print(nm,N,'S h2',S/N**2,'Z h2',Z/N**2,'面積',4*.25*.3)
    print('  最大/最小',max(r)/min(r))
r=[]
def dB(x,y,t):
    X=x-.5;Y=y-.5;th=np.arctan2(Y,X);a=.1*np.cos(2*np.pi*t);R=.25*(1+a*np.cos(2*th));Rt=-.5*a*np.sin(2*th)
    return (np.hypot(X,Y)-R)/np.sqrt(1+(Rt/R)**2)
for N in (24,48,96):
    S,Z=count(dB,grid(N),1/N); r.append((S+Z)/N**2); print('B',N,S/N**2,Z/N**2)
print('  最大/最小',max(r)/min(r))
def par(q):
    out=[];H=[]
    for n in (5,7,10,14):
        N=n*n;h=1/N;i=np.arange(N+1);x=i*h
        P=np.concatenate([np.stack([x,(np.round(x*x*N)+k)*h],-1) for k in range(-2,3)]) if q is None or q>=8 else None
        if P is None:
            m=int(np.ceil(.5**(q+1)/(q+1)*N))+2; P=np.concatenate([np.stack([x,(np.round(x*x*N)+k)*h],-1) for k in range(-m,m+1)])
        f=(lambda x,y,t:(y-x*x+0*t)/np.sqrt(1+4*x*x)) if q is None else (lambda x,y,t:(y-x*x-(t-.5)**(q+1)/(q+1))/np.sqrt(1+4*x*x))
        S,Z=count(f,P,h); H.append(h); out.append((S+Z)*h*h)
    return H,out
for q in (None,1,8): H,o=par(q); print('放物線 q',q,np.round(o,4),*sl(H,o))
o=[];H=[]
for N in (24,48,96):
    x=np.arange(N+1)/N;P=np.concatenate([np.stack([x,(np.round(x/2*N)+k)/N],-1) for k in(-1,0,1)])
    S,Z=count(lambda x,y,t:(y-x/2+0*t)/np.sqrt(1.25),P,1/N);o.append(S/N**2);H.append(1/N)
print('L',o,*sl(H,o))
rng=np.random.default_rng(1)
for N in (24,48):
    G=grid(N);h=1/N;c=0
    for _ in range(4000):
        s=.5+rng.random(2)*h; c+=bool((abs(np.hypot(G[:,0]-s[0],G[:,1]-s[1])-.25)<=h**4).any())
    print('F',N,c/4000,'期待',2*h**4*2*np.pi*.25/h**2)
