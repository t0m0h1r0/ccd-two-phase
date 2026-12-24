# pieces of one cell K for an area-preserving implicit-midpoint map  x'=x+D u(X), y'=y+D v(X), X=(x+x')/2, (u,v)=(psi_y,-psi_x)
# side='new': old rule (K is the target cell; Gauss in source coordinates, carried by the map).  side='old': overlap rule (K is the source cell; points in source coordinates)
# form='mix': 4 sides blended (transfinite);  form='one': one direction (outer x, inner y)
import numpy as np
from o3 import gam,dgam,gl
from p2 import ddg
class Vel:
    """u=U cos(k(y-ys)), v=V cos(k(x-xs)) + fold psi=(c/24)gam(x)gam(y) (jumps of the 3rd derivative on integer lines) + optional Theta band"""
    def __init__(s,U,V,k,xs,ys,c,th=None): s.__dict__.update(U=U,V=V,k=k,xs=xs,ys=ys,c=c/24,th=th)
    def swap(s): return Sw(s)
    def th_(s,x,y):
        dl,W,ka,X0,Y0,R=s.th   # psi_T=-dl sin(ka X)/ka chi(rho/W): v=dl cos chi
        X=x-X0;Y=y-Y0;r=np.hypot(X,Y);u=(r-R)/W;q=np.where(np.abs(u)<1,1-u*u,0.);ch=q**3;c1=-6*u*q*q/W;c2=(-6*q*q+24*u*u*q)/W**2
        rx,ry=X/r,Y/r;S,S1,S2=-dl*np.sin(ka*X)/ka,-dl*np.cos(ka*X),dl*ka*np.sin(ka*X)
        px,py=S1*ch+S*c1*rx,S*c1*ry; pxx=S2*ch+2*S1*c1*rx+S*(c2*rx*rx+c1*ry*ry/r);pxy=S1*c1*ry+S*(c2*rx*ry-c1*rx*ry/r);pyy=S*(c2*ry*ry+c1*rx*rx/r)
        return px,py,pxx,pxy,pyy
    def __call__(s,x,y):   # u,v,ux,uy,vx,vy
        c=s.c;gx,gy,dx,dy=gam(x),gam(y),dgam(x),dgam(y); u=s.U*np.cos(s.k*(y-s.ys))+c*gx*dy; v=s.V*np.cos(s.k*(x-s.xs))-c*dx*gy
        ux=c*dx*dy; uy=-s.U*s.k*np.sin(s.k*(y-s.ys))+c*gx*ddg(y); vx=-s.V*s.k*np.sin(s.k*(x-s.xs))-c*ddg(x)*gy; vy=-ux
        if s.th is not None: px,py,pxx,pxy,pyy=s.th_(x,y); u=u+py; v=v-px; ux=ux+pxy; uy=uy+pyy; vx=vx-pxx; vy=vy-pxy
        return u,v,ux,uy,vx,vy
class Sw:
    def __init__(s,v): s.v=v
    def __call__(s,x,y): u,v,ux,uy,vx,vy=s.v(y,x); return v,u,vy,vx,uy,ux
    def swap(s): return s.v
IT=11
PC=[0,0.,1.,0.]   # pieces, max sup|a|sup|b|, min Jacobian, max last move of the blend iteration
class Tile:
    def __init__(s,ph,K,D,vel,side,cut): s.ph,s.K,s.a,s.vel,s.side,s.cut=ph,K,D/2,vel,side,cut; s.sg=1. if K[1]+.5>ph.c[1] else -1.
    def arc(s,x): return s.ph.c[1]+s.sg*np.sqrt(np.maximum(s.ph.r**2-(x-s.ph.c[0])**2,1e-30))
    def mid(s,x,y):
        X,Y=x+0*y,y+0*x
        for _ in range(IT): u,v=s.vel(X,Y)[:2]; X,Y=x+s.a*u,y+s.a*v
        return X,Y
    def fwd(s,x,y): X,Y=s.mid(x,y); return 2*X-x,2*Y-y
    def V(s,l,y):          # vertical line l=(kind,val): x and dx/dy as functions of the source y
        t,c=l; a=s.a; X,Y=np.full_like(y,c),y+0.
        if t=='s': X,Y=s.mid(np.full_like(y,c),y); return np.full_like(y,c),0*y
        for _ in range(IT): u,v=s.vel(X,Y)[:2]; X=c-a*u if t=='c' else X; Y=y+a*v
        u,v,ux,uy,vx,vy=s.vel(X,Y)
        p=-a*uy/(1+a*ux) if t=='c' else 0*y     # dX/dY
        return X-a*u,((1-a*ux)*p-a*uy)/(1-a*vy-a*vx*p)
    def H(s,l,x):          # horizontal line / arc: y and dy/dx as functions of the source x
        t=l[0]; a=s.a; X=x+0.
        if t=='s': return np.full_like(x,l[1]),0*x
        if t=='o': y=s.arc(x); return y,-(x-s.ph.c[0])/(y-s.ph.c[1])
        Y=np.full_like(x,l[1] if t!='n' else s.K[1]+.5)
        for _ in range(IT+4):
            u,v=s.vel(X,Y)[:2]; X=x+a*u
            if t=='c': Y=l[1]-a*v
            elif t=='n': Y=s.arc(X+a*u)-a*v
        u,v,ux,uy,vx,vy=s.vel(X,Y)
        if t=='c': p=-a*vx/(1+a*vy)            # dY/dX
        elif t=='m': p=0*x
        else: xn=X+a*u; si=-(xn-s.ph.c[0])/(s.arc(xn)-s.ph.c[1]); p=(si*(1+a*ux)-a*vx)/(1+a*vy-si*a*uy)
        return Y-a*v,(-a*vx+(1-a*vy)*p)/(1-a*ux-a*uy*p)
    def lines(s,full):
        i,k=s.K; b,o=('c','s') if s.side=='new' else ('s','c'); u,v=[float(z) for z in s.vel(np.array(i+.5),np.array(k+.5))[:2]]; f=1. if s.side=='new' else -1.; a=s.a
        # positions in K's own coordinates decide order and presence
        def fam(j0,sh):
            L=[(float(j0),(b,float(j0))),(j0+1.,(b,j0+1.))]
            for j in range(j0-1,j0+3):
                p=j+f*2*a*sh
                if j0<p<j0+1: L.append((p,(o,float(j))))
                p=j+f*a*sh
                if s.cut and j0<p<j0+1: L.append((p,('m',float(j))))
            return [l for _,l in sorted(L,key=lambda t:t[0])]
        return fam(i,u),fam(k,v)
    def pieces(s):
        full=bool(s.ph.full(*s.K)); V,H=s.lines(full); A=('n',) if s.side=='new' else ('o',); i,k=s.K; below=(s.sg>0)==s.ph.inn
        yc=np.array([k+.5-(s.vel(np.array(i+.5),np.array(k+.5))[1]*2*s.a if s.side=='new' else 0.)]); xl,xr=float(s.V(V[0],yc)[0][0]),float(s.V(V[-1],yc)[0][0])
        if not full:
            xs=np.linspace(xl-1e-3,xr+1e-3,65); cuts=[]
            for h in H:
                g=s.H(h,xs)[0]-s.H(A,xs)[0]
                for j in np.nonzero(g[:-1]*g[1:]<0)[0]:
                    lo,hi,gl_=xs[j],xs[j+1],g[j]
                    for _ in range(52):
                        m=.5*(lo+hi); gm=float((s.H(h,np.array([m]))[0]-s.H(A,np.array([m]))[0])[0])
                        if gm*gl_>0: lo=m
                        else: hi=m
                    m=.5*(lo+hi)
                    if xl<m<xr: cuts.append(m)
            V=[l for _,l in sorted([(float(s.V(l,yc)[0][0]),l) for l in V]+[(m,('s',m)) for m in cuts],key=lambda t:t[0])]
        for L,R in zip(V[:-1],V[1:]):
            for B,T in zip(H[:-1],H[1:]):
                if not full:
                    y0=s.H(B,yc*0+.5*(xl+xr))[0]; xm=.5*(s.V(L,y0)[0]+s.V(R,y0)[0]); yb,yt,ya=[float(s.H(q,xm)[0][0]) for q in (B,T,A)]
                    if below:
                        if ya<=yb: continue
                        if ya<yt: T=A
                    else:
                        if ya>=yt: continue
                        if ya>yb: B=A
                yield L,R,B,T
    def rule(s,n=0,form='mix'):
        n0=n; o=[]
        for L,R,B,T in s.pieces():
            n=n0 if n0 else (24 if (B[0] in 'no' or T[0] in 'no') else 12); g,w=gl(n); g=(g+1)/2; w=w/2; S,T_=[z.ravel() for z in np.meshgrid(g,g,indexing='ij')]; WW=np.outer(w,w).ravel()
            if form=='mix':
                x=np.full_like(S,s.K[0]+.5); y=np.full_like(S,s.K[1]+.5)
                for _ in range(16): 
                    l,dl=s.V(L,y);r,dr=s.V(R,y);xn=l+S*(r-l);b,db=s.H(B,xn);t,dt=s.H(T,xn);yn=b+T_*(t-b); e=max(np.abs(xn-x).max(),np.abs(yn-y).max()); x,y=xn,yn
                    if e<2e-16*100: break
                l,dl=s.V(L,y);r,dr=s.V(R,y); al=dl+S*(dr-dl);be=db+T_*(dt-db);J=(r-l)*(t-b)/(1-al*be);PC[0]+=1;PC[1]=max(PC[1],float(np.abs(al).max()*np.abs(be).max()));PC[2]=min(PC[2],float(J.min()));PC[3]=max(PC[3],e);o.append((x,y,WW*J))
            else: o+=s.one(L,R,B,T,g,w)
        if not o: return None
        x,y,W=[np.concatenate(z) for z in zip(*o)]
        if s.side=='new': x,y=s.fwd(x,y)
        return x,y,W
    def one(s,L,R,B,T,g,w):
        # corners
        def cor(v,h):
            y=np.array([s.K[1]+.5]); 
            for _ in range(60): x=s.V(v,y)[0]; y=s.H(h,x)[0]
            return float(x[0]),float(y[0])
        def info(v):
            (xa,ya),(xb,yb)=cor(v,B),cor(v,T); ys=np.linspace(ya,yb,9); d=s.V(v,ys)[1]; e=None; j=np.nonzero(d[:-1]*d[1:]<0)[0]
            if len(j):
                lo,hi,dl=ys[j[0]],ys[j[0]+1],d[j[0]]
                for _ in range(50):
                    m=.5*(lo+hi)
                    if float(s.V(v,np.array([m]))[1][0])*dl>0: lo=m
                    else: hi=m
                e=.5*(lo+hi)
            return xa,xb,ya,yb,e,(float(s.V(v,np.array([e]))[0][0]) if e is not None else None)
        IL,IR=info(L),info(R); br=sorted({z for I in (IL,IR) for z in (I[0],I[1],I[5]) if z is not None}); o=[]
        for a,b in zip(br[:-1],br[1:]):
            if b-a<1e-15: continue
            x=a+(b-a)*g; yb=s.H(B,x)[0]; yt=s.H(T,x)[0]
            for q in range(len(x)):
                pts=[float(yb[q]),float(yt[q])]
                for v,I in ((L,IL),(R,IR)):
                    seg=[I[2],I[4],I[3]] if I[4] is not None else [I[2],I[3]]
                    for lo,hi in zip(seg[:-1],seg[1:]):
                        fl=float(s.V(v,np.array([lo]))[0][0])-x[q]; fh=float(s.V(v,np.array([hi]))[0][0])-x[q]
                        if fl*fh<0:
                            for _ in range(50):
                                m=.5*(lo+hi); fm=float(s.V(v,np.array([m]))[0][0])-x[q]
                                if fm*fl>0: lo=m
                                else: hi=m
                            pts.append(.5*(lo+hi))
                pts=sorted(p for p in pts if yb[q]<=p<=yt[q])
                for p,z in zip(pts[:-1],pts[1:]):
                    m=np.array([.5*(p+z)])
                    if z-p>0 and s.V(L,m)[0][0]<x[q]<s.V(R,m)[0][0]: o.append((np.full_like(g,x[q]),p+(z-p)*g,(b-a)*w[q]*(z-p)*w))
        return o
