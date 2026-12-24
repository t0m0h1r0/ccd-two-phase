import numpy as np
from numpy.fft import fft,ifft,fftfreq
from scipy.linalg import eigh
def curve(a,b,c,P=640):
    t=2*np.pi*np.arange(P)/P
    for _ in range(40):                      # 等弧長
        sp=np.sqrt((a*np.sin(t))**2+(b*np.cos(t))**2)
        T=np.linspace(0,2*np.pi,P,endpoint=False);f=np.sqrt((a*np.sin(T))**2+(b*np.cos(T))**2)
        F=fft(f)/P;k=fftfreq(P,1/P);kk=np.arange(1,80)
        S=F[0].real*t+2*np.real((np.exp(1j*np.outer(t,kk))-1)@(F[1:80]/(1j*kk)));L=2*np.pi*F[0].real
        t=t-(S-L*np.arange(P)/P)/sp
    X=np.c_[c[0]+a*np.cos(t),c[1]+b*np.sin(t)];n=np.c_[b*np.cos(t),a*np.sin(t)];n/=np.linalg.norm(n,axis=1)[:,None]
    return X,n,L
def run(cs,M,K=128):
    G=0;Bs=[];D=[];Xs=[]
    for i,(X,n,L) in enumerate(cs):
        P=len(X);s=2*np.pi*np.arange(P)/P;tt=np.c_[-n[:,1],n[:,0]]
        for m in range(M+1):
            for q in([np.cos] if m==0 else [np.cos,np.sin]):
                for v in(n,tt):
                    f=np.zeros((len(cs),P,2));f[i]=q(m*s)[:,None]*v*L/P;Bs.append(f)
                    D.append(L*(1 if m==0 else .5)/(4*np.sqrt(1+m*m)*2*np.pi/L))
    Bs=np.array(Bs);nb=len(Bs);X=np.concatenate([c[0] for c in cs]);F=Bs.reshape(nb,-1,2)
    ky=np.arange(-K,K+1);Ey=np.exp(-1j*np.outer(ky,X[:,1]))
    for kx in range(-K,K+1):
        e=np.exp(-1j*kx*X[:,0]);h=[Ey@(F[:,:,j].T*e[:,None]) for j in(0,1)]
        k2=kx*kx+ky*ky;w=1/(1+k2)/(2*np.pi)**2;kk=np.where(k2==0,1,k2)
        # 射影：k⊥ の成分（k=0 は全部）
        p=(-ky[:,None]*h[0]+kx*h[1])/np.sqrt(kk)[:,None];G=G+np.real((p.conj().T*w)@p)
        if kx==0:
            for j in(0,1):G+=np.real(np.outer(h[j][K].conj(),h[j][K]))*w[K]
    d=np.sqrt(np.array(D));l,U=np.linalg.eigh(G/np.outer(d,d));return l,U/d[:,None]
A=[curve(1,1.5,(2.9,3.3))];Bb=[curve(.7,.7,(1.8,2.6)),curve(.5,.5,(4.3,3.7))]
for nm,cs in(("ellipse",A),("two",Bb)):
    for M in(8,16):
        l,U=run(cs,M);z=len(cs);nb=len(l)//z;idx=[i*nb for i in range(z)]
        V=U[:,:z];V=V/np.linalg.norm(V,axis=0);o=np.delete(V,idx,0)
        print(nm,M,"zeros",l[:z],"rest",l[z],l[-1],"off",abs(o).max(),flush=True)
