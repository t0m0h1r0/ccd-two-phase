import numpy as np
gx,gw=np.polynomial.legendre.leggauss(5); GX,GW=np.polynomial.legendre.leggauss(20)
def b3(t):
    a=abs(t); return np.where(a<1,2/3-a*a+a**3/2,np.where(a<2,(2-a)**3/6,0))
g=lambda s:-2*np.pi*np.sin(2*np.pi*s)
def rule(br,x,w):
    a,b=br[:-1,None],br[1:,None]; return ((a+b)/2+(b-a)/2*x).ravel(),((b-a)/2*w).ravel()
def func(N,s,w):
    t=s[:,None]*N-np.arange(N); t=(t+N/2)%N-N/2
    return (w*g(s))@b3(t)
P={}
for N in (32,64,128,256):
    nod=np.arange(3*N//4+1)*4/(3*N); lin=np.arange(N+1)/N
    al=np.unique(np.round(np.r_[nod,lin]*3*N)).astype(float)/(3*N)
    ex=func(N,*rule(al,GX,GW)); r=[]
    for br in (nod,al):
        e=ex-func(N,*rule(br,gx,gw))
        # 係数の周波数 k、エイリアス込みのノルム
        k=np.arange(N); eh=np.fft.fft(e); out=[]
        for p in (1.5,1.0):
            S=np.zeros(N)
            for m in range(-40,41):
                q=k+m*N; S+=(2*np.pi*abs(q))**(2*p)*(np.sinc(q/N)**4/N)**2
            i=k>0; out.append(np.sqrt((abs(eh[i])**2/S[i]).sum())/N)
        r+=out
    P[N]=r; print(N,'切らない H1/2 %.3e L2 %.3e | 切る %.1e %.1e | 定数 %.1e'%(*r,abs(e.sum())))
v=np.array([P[n] for n in P]); print('傾き',np.log2(v[:-1,:2]/v[1:,:2]))
