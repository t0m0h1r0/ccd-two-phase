import numpy as np
for q in (8,20):
    H=[];o=[]
    for n in (5,7,10,14):
        N=n*n;h=1/N;i=np.arange(N+1);x=i*h;t=np.arange(0,1+h*h/2,h*h);S=Z=0
        m=(t-.5)**(q+1)/(q+1)
        for k in (-1,0,1):
            y=(np.round(x*x*N)+k)*h
            for a in range(0,N+1,50):
                d=((y-x*x)[a:a+50,None]-m[None])/np.sqrt(1+4*x[a:a+50,None]**2)
                S+=int((abs(d)<=h**4*(1+1e-6)+1e-14).sum());s=d>0;Z+=int((s[:,1:]!=s[:,:-1]).sum())
        H.append(h);o.append((S+Z)*h*h*n/(n+1))
    print('q',q,np.round(o,3),np.diff(np.log(o))/np.diff(np.log(H)),np.polyfit(np.log(H),np.log(o),1)[0])
rng=np.random.default_rng(2)
for N in (24,48):
    g=(np.arange(N+1)-N/2)/N;G=np.stack(np.meshgrid(g,g,indexing='ij'),-1).reshape(-1,2);h=1/N
    G=G[abs(np.hypot(G[:,0],G[:,1])-.25)<2*h];c=0;M=200000
    for a in range(0,M,2000):
        s=rng.random((2000,2))*h
        c+=int((abs(np.hypot(G[None,:,0]-s[:,None,0],G[None,:,1]-s[:,None,1])-.25)<=h**4).any(1).sum())
    e=2*h**4*2*np.pi*.25/h**2;print('F',N,c,c/M/e)
