import numpy as np
H=lambda x,y,e: e*(np.sin(1.3*x+.4)*np.cos(y)+.5*x*np.abs(x)*np.cos(2*y))
def G(x,y,e): return e*(1.3*np.cos(1.3*x+.4)*np.cos(y)+np.abs(x)*np.cos(2*y)), e*(-np.sin(1.3*x+.4)*np.sin(y)-x*np.abs(x)*np.sin(2*y))
def mid(x,y,e):
    X,Y=x.copy(),y.copy()
    for _ in range(80):
        hx,hy=G((x+X)/2,(y+Y)/2,e); X,Y=x+hy,y-hx
    return X,Y
n=200001; s=np.linspace(0,1,n); x=-.7+1.5*s; y=.2+.5*s
R=[]
for e in (.1,.05,.025):
    X,Y=mid(x,y,e); I=lambda a,b: .5*np.sum(a[:-1]*b[1:]-a[1:]*b[:-1])
    c=lambda a,b,p,q: .5*(a*q-b*p)
    # 閉じた輪: 像を進み、直線で戻り、元を逆に
    A=I(X,Y)+c(X[-1],Y[-1],x[-1],y[-1])-I(x,y)+c(x[0],y[0],X[0],Y[0])
    mx,my,dx,dy=(x+X)/2,(y+Y)/2,X-x,Y-y
    # d=(H_y,-H_x): d×dm = H_y dm_y + H_x dm_x = dH
    end=lambda i: H(mx[i],my[i],e)
    # 1/2[m×d] は端の直線の分と打ち消すかを両方見る
    b=.5*(mx*dy-my*dx)
    r1=A-(end(-1)-end(0)); r2=r1-(b[-1]-b[0])
    r3=A-(H(x[-1],y[-1],e)-H(x[0],y[0],e))
    print('A',e,'A=%.6e 直線で閉じた輪−ΔH(m)=%.2e  さらに−½[m×d]=%.2e  元の端で読む=%.2e'%(A,r1,r2,r3)); R.append(abs(r3))
print('A2 slope',np.log2(np.array(R[:-1])/np.array(R[1:])))
T=.25;h=1/64;tau=h*h;N=int(round(T/tau))
lam=np.geomspace(9.8,1e9,40001)
for nu in (1e2,1e3):
    z=nu*tau*lam; Rr=(2-z)/(2+z)
    print('B1',nu,(lam**-.5*np.maximum(1,z/2)*(1-np.abs(Rr)**N)).max()/np.sqrt(nu*T))
rng=np.random.default_rng(0); w=0
for nu in (1,1e2,1e4,1e8):
    z=nu*tau*np.geomspace(9.8,1e5,400); Rr=(2-z)/(2+z)
    wst=(1-Rr)*(1-np.abs(Rr)**N)/np.where(np.abs(Rr)<1,1-np.abs(Rr),1); w1=wst.max()/(2*N)
    u=np.zeros((200,400))
    for k in range(N): u=Rr*u+(1-Rr)*rng.choice([-1,1],(200,1))
    print('B2/3',nu,'最悪÷2N %.3f 乱数÷2N %.3f  τの源の応答 %.3f (2T=%.2f)'%(w1,np.abs(u).max()/(2*N),wst.max()*tau,2*T))
q=[]
for m in (16,32,64,128,256):
    x=np.linspace(0,1,256*64+1); g=np.maximum(0,1-m*x); r=g-(1-x); q.append(np.sqrt(np.trapezoid(r*r,x)/np.trapezoid(g*g,x)))
print('C',q,np.log2(np.array(q[1:])/np.array(q[:-1])))
