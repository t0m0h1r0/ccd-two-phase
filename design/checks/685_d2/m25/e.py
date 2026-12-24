import numpy as np
N=48;k=np.fft.fftfreq(N,1/N);KX,KY=np.meshgrid(k,k,indexing='ij');K2=KX**2+KY**2;K2i=np.where(K2>0,1/np.where(K2>0,K2,1),0)
g=np.arange(N)*2*np.pi/N;X0=np.array(np.meshgrid(g,g,indexing='ij'))
F=np.fft.fft2;I=lambda a:np.fft.ifft2(a).real
def P(u):
    a,b=F(u[0]),F(u[1]);d=(KX*a+KY*b)*K2i;return np.array([I(a-KX*d),I(b-KY*d)])
def ev(u,p):
    ex=np.exp(1j*np.outer(p[0].ravel(),k));ey=np.exp(1j*np.outer(p[1].ravel(),k))
    return np.array([(np.einsum('pi,ij,pj->p',ex,F(c)/N**2,ey,optimize=True)).real.reshape(N,N) for c in u])
def fix(f,x,n=60):
    for _ in range(n):
        y=f(x);d=abs(y-x).max();x=y
        if d<1e-14:break
    return x
def step(y,t):
    x0=fix(lambda q:X0-t/2*ev(y,q),X0)          # x0+(t/2)y(x0)=格子
    ym=P(ev(y,x0))
    mid=fix(lambda q:X0-t/2*ev(ym,q),X0)         # 中点。始点=2mid-格子
    s=2*mid-X0; ys=ev(y,s); st=2*ev(ym,s+t/2*ys)-ys
    return P(st),st-P(st)
x,yy=X0
psi=np.sin(x)*np.cos(yy)+.4*np.cos(2*x-yy)+.3*np.sin(x+2*yy)
dx=lambda f:I(1j*KX*F(f));dy=lambda f:I(1j*KY*F(f));lap=lambda f:I(-K2i*F(f))
u0=np.array([dy(psi),-dx(psi)])
nl=lambda a,b:np.array([a[0]*dx(b[i])+a[1]*dy(b[i]) for i in(0,1)])
div=lambda a:dx(a[0])+dy(a[1]);gr=lambda f:np.array([dx(f),dy(f)])
A=lambda u:-gr(lap(-div(nl(u,u))))            # D_tu=-∇p
ut=lambda u:A(u)-nl(u,u)
e=1e-4;Dtt=(A(u0+e*ut(u0))-A(u0-e*ut(u0)))/(2*e)+nl(u0,A(u0));gp=gr(lap(div(Dtt)))
nm=lambda a:np.sqrt((a**2).sum()/N**2)
r=[]
for t in(.04,.02,.01,.005):
    _,q=step(u0,t);r.append(nm(q));print(t,nm(q),'比',-(q*gp).sum()/(gp**2).sum()/(t*t/4),'残り/全体',nm(q+t*t/4*gp)/nm(q))
r=np.array(r);print('傾き',np.log2(r[:-1]/r[1:]))
S=[];U=[]
for n in(10,20,40,80):
    u=u0;s=0
    for _ in range(n): u,q=step(u,.4/n);s+=nm(q)**2/2
    S.append(s);U.append(u)
S=np.array(S);print('ΣD_num',S,np.log2(S[:-1]/S[1:]));d=[nm(U[i]-U[i+1]) for i in range(3)];print('速度の差',d,np.log2(d[0]/d[1]),np.log2(d[1]/d[2]))
