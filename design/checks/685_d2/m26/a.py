import numpy as np
r=np.random.default_rng(0);g=(5**.5-1)/2
def S(k,th,n): # |sum_{m<n} e^{2πi k th m}|
    a=np.exp(2j*np.pi*((k*th)%1));d=1-a
    return np.where(abs(d)<1e-13,n,abs(1-a**n)/np.where(abs(d)<1e-13,1,abs(d)))
for K in(64,256):
    k=np.arange(1,K+1)
    # A 節点の上で直に足す
    Nc=K;s0=np.arange(Nc)/Nc;d=.05/K;P=round(1/d);res=[]
    for _ in range(20):
        c=r.normal(size=K)+1j*r.normal(size=K)
        m=np.zeros(4*K,complex);m[1:K+1]=c
        ng=P;assert ng%Nc==0
        s=np.arange(ng)/ng;D=(np.exp(2j*np.pi*np.outer(s,k))@c).real*(1+np.cos(2*np.pi*Nc*s))
        C=np.concatenate([[0],np.cumsum(np.tile(D,17))])*d
        i=(s0*ng).round().astype(int);out=[]
        for T in(1,4,16):
            mx=0
            for n in range(1,T*P+1,7):
                q=C[i+n]-C[i];q=q-q.mean();mx=max(mx,np.sqrt((q**2).mean()))
            out.append(mx)
        res.append(out)
    print('A',K,np.median(np.array(res)/np.array(res)[:,:1],0))
    f=lambda th,w,n:np.sqrt((w**2*S(k,th,n)**2).sum())
    n1,n2=4,K//4;w=np.ones(K)
    print('B',K,np.log(f(g,w,n2)/f(g,w,n1))/np.log(n2/n1),'C',np.log(f(0,w,n2)/f(0,w,n1))/np.log(n2/n1))
    v=[f(g,k**-4.,n) for n in range(1,2000)];print('D',max(v)/max(v[:4]))
    big=[f(g,w,n)/f(g,w,1) for n in(K//4,K,4*K,16*K,64*K)];print('  L²の増え n=K/4..64K',np.round(big,1),' √n',np.round(np.sqrt([K//4,K,4*K]),1))
