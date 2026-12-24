import numpy as np
rng=np.random.default_rng(16); a,b=1.,.6; n=40
def X(p): return np.stack([a*np.cos(p),b*np.sin(p)],-1)
def X1(p): return np.stack([-a*np.sin(p),b*np.cos(p)],-1)
def X2(p): return -X(p)
def sp(p): return np.hypot(*np.moveaxis(X1(p),-1,0))
def nor(p): d=X1(p); return np.stack([d[...,1],-d[...,0]],-1)/sp(p)[...,None]
def kap(p): return a*b/sp(p)**3
q=np.linspace(0,2*np.pi,20001)[:-1]; h=sp(q).mean()*2*np.pi/n; W=2*h; dp=2*np.pi/n
def foot(x):
    p=np.arctan2(x[...,1]/b,x[...,0]/a)
    for _ in range(60):
        r=x-X(p); f=(r*X1(p)).sum(-1); d=(r*X2(p)).sum(-1)-sp(p)**2
        s=f/d; p=p-s
        if np.abs(s).max()<1e-15: break
    return p,((x-X(p))*nor(p)).sum(-1)
def chi(t):
    s=np.clip((np.abs(t)/W-.5)/.5,0,1); c=1-s**4*(35-84*s+70*s**2-20*s**3)
    d=-140*s**3*(1-s)**3/(.5*W)*np.sign(t); return c,d
cf=rng.standard_normal(n)
def F(p,co):
    u=(p/dp)%n; j=np.floor(u).astype(int)%n; s=u-np.floor(u)
    c0,c1,c2=co[(j-1)%n],co[j],co[(j+1)%n]
    v=.5*(1-s)**2*c0+(.5+s-s*s)*c1+.5*s*s*c2
    return v,(-(1-s)*c0+(1-2*s)*c1+s*c2)/dp
gm=np.abs(F(q,cf)[1]/sp(q)).max(); cf/=gm   # 隙間（長さ）の最大 = 1
def vel(x,amp,bad=0,jump=0,side=None):
    p,t=foot(x); f,f1=F(p,amp*cf); f1=f1*(1+bad)
    if jump: f=f+jump*(side>0)
    c,d=chi(t); J=sp(p)*(1+kap(p)*t); T=X1(p)/sp(p)[...,None]
    # 流れ: 法線の速さ F'chi/J, 接線の速さ -F chi' (発散0)
    return (f1*c/J)[...,None]*nor(p)-(f*d)[...,None]*T
def mid(x,amp,**k):
    y=x+vel(x,amp,**k)
    for _ in range(100):
        z=x+vel(.5*(x+y),amp,**k); e=np.abs(z-y).max(); y=z
        if e<1e-16: break
    return y
def eul(x,amp,**k): return x+vel(x,amp,**k)
def area(P,o):  # o からの相対で桁落ちを避ける
    P=P-o; Q=np.roll(P,-1,0); return .5*(P[:,0]*Q[:,1]-P[:,1]*Q[:,0]).sum()
def poly(c,e1,e2,l1,l2,N):
    s=(np.arange(N)/N-.5); o=np.ones(N)*.5
    U=np.concatenate([s,o,-s,-o]); V=np.concatenate([-o,s,o,-s])
    return c+l1*U[:,None]*e1+l2*V[:,None]*e2
def change(m,pc,amp,**k):
    r=[]
    for N in (1000,2000):
        P=poly(*pc,N); A0=area(P,pc[0]); r.append((area(m(P,amp,**k),pc[0])-A0)/A0)
    R=(4*r[1]-r[0])/3; return R,abs(r[1]-r[0])
pcs=[]
for i in range(60):
    j=rng.integers(n); p=dp*(j+(0 if i%2 else rng.random())); t=[0,.62,.75,.9,.99][i%5]*W*rng.choice([-1,1])
    l=[.3,.03][i%3==0]*h; ar=[1,20][i%4==0]; th=rng.random()*np.pi; e=np.array([np.cos(th),np.sin(th)])
    pc=X(np.array(p))+t*nor(np.array(p)); pcs.append((pc,e,np.array([-e[1],e[0]]),l,l/ar))
res={}
for g in (1e-2,1e-3):
    amp=g*h; A=[change(mid,c,amp) for c in pcs]
    print('g/h',g,'A 最大',max(abs(x[0]) for x in A),'面積の計算の差',max(x[1] for x in A))
    p=np.linspace(0,2*np.pi,4001)[:-1]; t1=.3*h*np.cos(3*p)
    # 像の曲線 t_a: A(t_a)=A(t1)-F'
    S=sp(p);K=kap(p); f1=F(p,amp*cf)[1]; rhs=S*(t1+K*t1**2/2)-f1; ta=(np.sqrt(1+2*K*rhs/S)-1)/K
    y=mid(X(p)+ta[:,None]*nor(p),amp); pp,tt=foot(y); print('  像の残り',np.abs(tt-.3*h*np.cos(3*pp)).max(),'ずれ',np.abs(ta-t1).max())
    c1=max(abs(change(mid,c,amp,bad=.01)[0]) for c in pcs); c2=max(abs(change(eul,c,amp)[0]) for c in pcs)
    # 対照3 射線 p0 の両側の像の隙間
    p0=dp*7; t=np.linspace(.5*W,W,4001); ln=X(np.array(p0))+t[:,None]*nor(np.array(p0)); J=.1*g*h*h
    L=mid(ln,amp,jump=J,side=-np.ones(len(t))); Rr=mid(ln,amp,jump=J,side=np.ones(len(t)))
    G=np.concatenate([L,Rr[::-1]]); c3=abs(area(G,ln[0]))/(h*h)
    res[g]=(c1,c2,c3); print('  対照1',c1,'対照2',c2,'対照3 隙間/h²',c3,' 跳び/h²',J/h/h)
r=res; print('傾き',[float(np.log10(r[1e-2][i]/r[1e-3][i])) for i in range(3)])
