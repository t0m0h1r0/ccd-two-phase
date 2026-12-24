import numpy as np
P=np.polynomial.polynomial
rng=np.random.default_rng(11); Zc=rng.normal(size=(6,6)); Zi=np.zeros((6,7)); Zi[:,1:]=Zc/np.arange(1,7)
Z=lambda x,y:P.polyval2d(x,y,Zi)
vp=np.array([.45,.03,-.05,.04]); v=lambda y:P.polyval(y,vp)
def rr(p,lo=0,hi=1):
    r=P.polyroots(p); r=r[abs(r.imag)<1e-9].real; return sorted(x for x in r if lo<x<hi)
def setup(kind,A):
    if kind==3: c=P.polyfromroots([.1,.5,.8])*1.; hq=np.array([.012,-.035,.03,0.])
    else: c=-P.polyfromroots([.2,.7]); c=np.r_[c,0.]; hq=np.array([.05,-.09,.12,0.])
    return A*c,A*hq
def quad(f,a,b,n): g,w=np.polynomial.legendre.leggauss(n); s=(a+b)/2+(b-a)/2*g; return (b-a)/2*(w@f(s))
def comp(q,p): # q(p(t))
    r=np.array([0.]); 
    for a in q[::-1]: r=P.polyadd(P.polymul(r,p),[a])
    return r
def I(c,H,n):
    R=np.zeros((2,2)) # [左右][下上]
    # 弧と v の交点: y - c(v(y))=0
    yv=rr(P.polysub([0,1],comp(c,vp)),0,1); 
    bx=sorted(set([0,1]+rr(c)+rr(P.polysub(c,H))+[v(y) for y in yv]))
    for a,b in zip(bx[:-1],bx[1:]):
        m=(a+b)/2;ym=P.polyval(m,c)
        if ym<=0: continue
        lr=0 if m<v(ym) else 1; ud=0 if ym<P.polyval(m,H) else 1
        R[lr,ud]+=quad(lambda x:Z(x,P.polyval(x,c)),a,b,n)
    yh=rr(P.polysub([0,1],comp(H,vp)),0,1)
    bx=sorted(set([0,1]+rr(H)+rr(P.polysub(c,H))+[v(y) for y in yh])); 
    for a,b in zip(bx[:-1],bx[1:]):
        m=(a+b)/2;ym=P.polyval(m,H)
        if not 0<ym<P.polyval(m,c): continue
        lr=0 if m<v(ym) else 1; q=quad(lambda x:Z(x,P.polyval(x,H)),a,b,n); R[lr,0]+=q;R[lr,1]-=q
    by=sorted(set([0,1]+yv+yh)); dv=P.polyder(vp)
    for a,b in zip(by[:-1],by[1:]):
        m=(a+b)/2;x=v(m)
        if not m<P.polyval(x,c): continue
        ud=0 if m<P.polyval(x,H) else 1
        q=quad(lambda y:Z(v(y),y)*P.polyval(y,dv),a,b,n); R[0,ud]-=q;R[1,ud]+=q
    return R,(len(rr(c)),len(rr(P.polysub(c,H))),len(yv),len(yh))
def direct(c,n):
    b=[0]+rr(c)+[1]; return sum(quad(lambda x:Z(x,P.polyval(x,c)),p,q,n) for p,q in zip(b[:-1],b[1:]) if P.polyval((p+q)/2,c)>0)
def area(c): 
    b=[0]+rr(c)+[1]; return sum(quad(lambda x:P.polyval(x,c),p,q,8) for p,q in zip(b[:-1],b[1:]) if P.polyval((p+q)/2,c)>0)
def ref(c,H,N=2000000):
    x=(np.arange(N)+.5)/N; C=np.maximum(P.polyval(x,c),0); h=np.clip(P.polyval(x,H),0,C)
    # x<v(y) となる y の集合: v は単調増か確かめ、逆に解く（Newton）
    y=np.clip((x-.45)/.03,0,1)
    yy=np.linspace(0,1,200001); vv=v(yy); assert (np.diff(vv)>0).all(); y=np.interp(x,vv,yy)
    for _ in range(4): y=np.where((x>vv[0])&(x<vv[-1]),y-(v(y)-x)/P.polyval(y,P.polyder(vp)),y)
    y=np.where(x<=vv[0],0,np.where(x>=vv[-1],1,y)) # 左 = {y>y*}
    f=lambda lo,hi:np.where(hi>lo,Z(x,hi)-Z(x,lo),0).sum()/N
    return np.array([[f(np.maximum(y,0),h),f(np.maximum(y,h),C)],[f(0*x,np.minimum(y,h)),f(h,np.minimum(y,C))]])
for k in(3,2):
    for A in(1,1e-2,1e-4,1e-6,1e-8):
        c,H=setup(k,A);S=area(c);R={n:I(c,H,n) for n in(6,12,16,24)}
        d=lambda n:abs(R[n][0]-R[24][0]).max()/S
        s=[abs(R[n][0].sum()-direct(c,n))/S for n in(6,12)]
        print(k,A,"area %.1e"%S,"交点 弧-線,弧-H,弧-v,H-v",R[24][1],"6:%.1e 12:%.1e 16:%.1e"%(d(6),d(12),d(16)),"和 6:%.1e 12:%.1e"%tuple(s),"参照 %.1e"%(abs(ref(c,H)-R[24][0]).max()/S) if A in(1,1e-4) else "")
