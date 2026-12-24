import numpy as np
G,W=np.polynomial.legendre.leggauss(60);G=(G+1)/2;W=W/2
M=np.array([[1,0,0,0],[1,1,1,1],[1,1/2,1/3,1/4],[1/2,1/3,1/4,1/5]])
T=2*np.pi
def E(h,V,Zx,kind,x0=.137,y0=.211):
    t=h*h;tot=0
    c=[(x0,y0),(x0+h,y0),(x0+h,y0+h),(x0,y0+h)]
    for i in range(4):
        a=np.array(c[i]);b=np.array(c[(i+1)%4]);
        def X(s): p=a[:,None]+(b-a)[:,None]*s; return p+t*np.array(V(*p,h))
        d=1e-0
        # 微分は s の Chebyshev 補間で
        n=48;q=(1-np.cos(np.pi*np.arange(n+1)/n))/2
        P=[np.polynomial.chebyshev.Chebyshev.fit(q,X(q)[k],n,domain=[0,1]) for k in(0,1)]
        e0,e1=X(np.array([0.]))[:,0],X(np.array([1.]))[:,0]
        def I(f,df): return (W*Zx(f[0],f[1],h)*df[1]).sum()
        ex=I([p(G) for p in P],[p.deriv()(G) for p in P])
        if kind==1: f=[e0[k]+(e1[k]-e0[k])*G for k in(0,1)];df=[np.full_like(G,e1[k]-e0[k]) for k in(0,1)]
        else:
            Y=X(G);cf=[np.linalg.solve(M,[e0[k],e1[k],W@Y[k],W@(G*Y[k])]) for k in(0,1)]
            f=[np.polyval(q_[::-1],G) for q_ in cf];df=[np.polyval((q_[1:]*[1,2,3])[::-1],G) for q_ in cf]
        tot+=ex-I(f,df)
    return tot/h**2/t
Vs=lambda x,y,h:(np.sin(T*y+.3)+.4*np.cos(T*(x+y)),np.cos(T*x)+.3*np.sin(T*(x-y)))
def Vr(x,y,h): a=Vs(x,y,h);k=T/h;return a[0]+np.sin(k*(.7*x+y)+.4),a[1]+np.cos(k*(x-.6*y)+1.1)
V3=lambda x,y,h:(y**3-x*x,x**3+y*y)
Zs=lambda x,y,h:x-np.cos(T*x+.5)/T*np.cos(T*y+.2)      # z=1+sin cos
def Zr(x,y,h): k=T/h;return Zs(x,y,h)-np.cos(k*x+.9)/k*np.cos(.8*k*y+.3)
Z1=lambda x,y,h:x
def run(nm,mk,hs,Z):
    for k in(1,3):
        e=[]
        for h in hs:
            A=mk(h);V=lambda x,y,h:tuple(s+A*(r-s) for s,r in zip(Vs(x,y,h),Vr(x,y,h)))
            e.append(np.sqrt(np.mean([((E(h,V,Z,k,.137+i/3,.211+j/3)-E(h,Vs,Z,k,.137+i/3,.211+j/3))/A)**2 for i in range(3) for j in range(3)])))
        print(nm,"直線" if k==1 else "3次",["%.2e"%v for v in e],"slopes",np.round(np.log2(np.array(e[:-1])/e[1:]),2))
hs=[2.**-j for j in range(2,6)]
run("A=h^3 z smooth",lambda h:h**3,hs,Zs); run("A=h^3 z=1",lambda h:h**3,hs,Z1)
run("A=h^2 z smooth",lambda h:h**2,hs,Zs)
