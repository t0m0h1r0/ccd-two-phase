# pieces for the composite map Theta o Psi (one step), current sheet C5-C10. source coordinates; blended rule; piece weights scaled to the closed-form piece area (C8), pieces of round-off area dropped (C9)
import numpy as np
from o3 import gam,gl
from tile import Tile as T0
STAT=dict(pc=0,ab=0.,minJ=1.,drop=0,dropA=0.,cross=0,edge=0.,scale=0.,neg=0,Kres=0.)
class Tile(T0):
    def __init__(s,ph,K,D,vel,side,cut,psi,th): super().__init__(ph,K,D,vel,side,cut); s.psi,s.th=psi,th; s.o=np.array([K[0]+.5,K[1]+.5]); q=s.ph.c; s.far=abs(np.hypot(*(s.o-np.array(q)))-ph.r)>th.W+1.2
    def F(s,x,y,jac=True):
        x=x+0.*y;y=y+0.*x
        if not jac: X,Y=s.psi.fwd(x,y); return (X,Y) if s.far else s.th.fwd(X,Y)
        X,Y,A=s.psi.fwd(x,y,True)
        if s.far: return X,Y,A
        X,Y,B=s.th.fwd(X,Y,True); return X,Y,B@A
    def fwd(s,x,y): return s.F(x,y,False)
    def V(s,l,y):
        if l[0]!='c': return T0.V(s,l,y)
        y=np.asarray(y,float); x=T0.V(s,l,y)[0]
        for _ in range(8):
            X,Y,J=s.F(x,y); e=(X-l[1])/J[...,0,0]; x=x-e
            if np.abs(e).max(initial=0.)<2e-15: break
        return x,-J[...,0,1]/J[...,0,0]
    def H(s,l,x):
        t=l[0]
        if t not in 'cn': return T0.H(s,l,x)
        x=np.asarray(x,float); y=T0.H(s,l,x)[0]; R=s.ph.r; cx,cy=s.ph.c
        for _ in range(8):
            X,Y,J=s.F(x,y)
            if t=='c': g,gx,gy=Y-l[1],J[...,1,0],J[...,1,1]
            else: r=np.hypot(X-cx,Y-cy); g=r-R; a,b=(X-cx)/r,(Y-cy)/r; gx,gy=a*J[...,0,0]+b*J[...,1,0],a*J[...,0,1]+b*J[...,1,1]
            e=g/gy; y=y-e
            if np.abs(e).max(initial=0.)<4e-15: break
        return y,-gx/gy
    # ---- stationary points: of Psi (s,m lines) and of the whole map (s,c lines)
    def zero2(s,j,ax):
        p=T0.zero(s,j,ax)
        if p is None: return None
        if s.far: return (p,)
        sec=lambda f,a,b: s.sec(f,a,b)
        q=sec((lambda q:float((s.fwd(np.array([float(j)]),np.array([q]))[0]-j)[0])) if ax==0 else (lambda q:float((s.fwd(np.array([q]),np.array([float(j)]))[1]-j)[0])),p,p+1e-4)
        if not s.cut: return (q,)
        G=s.V if ax==0 else s.H; r=sec(lambda z:float((G(('m',float(j)),np.array([z]))[0]-G(('c',float(j)),np.array([z]))[0])[0]),q,2*q-p+1e-9); return p,q,r
    @staticmethod
    def sec(f,a,b):
        fa,fb=f(a),f(b)
        for _ in range(14):
            if fb==fa: break
            a,b,fa=b,b-fb*(b-a)/(fb-fa),fb; fb=f(b)
            if abs(b-a)<1e-13: break
        return b
    def split2(s,ax):
        j=s.K[ax]; p,q=s.zero2(j,ax),s.zero2(j+1,ax)
        if p is None or q is None: return []
        t='c' if s.side=='new' else 's'; k=s.K[1-ax]; x=np.array([j+.5]); e=[float((s.H((t,float(z)),x) if ax==0 else s.V((t,float(z)),x))[0][0]) for z in (k,k+1)]; L=[]
        for a,b in zip(p,q):
            m=.5*(a+b)
            if e[0]<m<e[1] and not any(abs(m-(l[2]+.5*l[3]))<1e-12 for l in L): L.append(('l',float(j),a,b-a))
        return sorted(L,key=lambda l:l[2]+.5*l[3])
    def pieces(s):
        full=bool(s.ph.full(*s.K)); i,k=s.K; b='c' if s.side=='new' else 's'; A=('n',) if s.side=='new' else ('o',); below=(s.sg>0)==s.ph.inn; x0=np.array([i+.5]); y0=np.array([k+.5]); near=lambda l,z:l[1]==float(z)
        def cuts(ax):
            g=(lambda l:float((s.H(l,x0) if ax==0 else s.V(l,y0))[0][0])); kk=s.K[1-ax]; ls=[None]+s.split2(ax)+[None]; e=[g((b,float(kk)))]+[g(l) for l in ls[1:-1]]+[g((b,kk+1.))]; return [(e[n],e[n+1],ls[n],ls[n+1]) for n in range(len(ls)-1)]
        def fam(ax,at,lo,hi,z):
            if lo is not None and hi is not None: return [lo,hi]
            L=s.fam(ax,at)
            if hi is not None: return [l for l in L if near(l,z)]+[hi]
            if lo is not None: return [lo]+[l for l in L if near(l,z+1)]
            return L
        for xa,xb,l0,l1 in cuts(1):
            for ya,yb,m0,m1 in cuts(0): yield from s.box(fam(0,.5*(ya+yb),l0,l1,i),fam(1,.5*(xa+xb),m0,m1,k),A,full,below,.5*(ya+yb))
    # ---- closed-form area: x1 dy1 - x0 dy0 = dS, S=(M_x-x_K)u_y+psi(M) for each midpoint map
    def S(s,x,y):
        v=s.vel; X,Y=s.psi.mid(x,y); D=2*s.a; u=v(X,Y); ps=lambda a,b:D*(v.U*(np.sin(v.k*(b-v.ys))/v.k if v.k else b)-v.V*(np.sin(v.k*(a-v.xs))/v.k if v.k else a)+v.c*gam(a)*gam(b)); r=(X-s.o[0])*D*u[1]+ps(X,Y)-ps(*s.o)
        if s.far: return r
        X1,Y1=2*X-x,2*Y-y; M=s.th.mid(X1,Y1); Vt,_=s.th.vel(M[...,0],M[...,1]); q,d,*_=s.th.c1.frame(M[...,0],M[...,1]); ch=s.th.chi(d)[0]; return r+(M[...,0]-s.o[0])*Vt[...,1]-np.where(ch>0,s.th.E(q)*ch,0.)
    def arcint(s,a,b):   # int x dy along the circle, x from the cell centre
        cx,cy=s.ph.c; R=s.ph.r; ta,tb=np.arctan2(a[1]-cy,a[0]-cx),np.arctan2(b[1]-cy,b[0]-cx); d=tb-ta; m=.5*(ta+tb); return (cx-s.o[0])*(b[1]-a[1])+R*R/2*(d+np.sin(d)*np.cos(2*m))
    def edge(s,l,ax,p,q):   # int x0 dy0 from corner p to corner q along line l
        t=l[0]; xK=s.o[0]
        if t=='s': return (l[1]-xK)*(q[1]-p[1]) if ax==0 else 0.
        if t=='l': return (.5*(p[0]+q[0])-xK)*(q[1]-p[1])
        if t=='o': return s.arcint(p,q)
        if t in 'cn':
            P,Q=[np.array([z[0]]) for z in (p,q)],None; x=np.array([p[0],q[0]]);y=np.array([p[1],q[1]]); Sv=s.S(x,y); X1,Y1=s.fwd(x,y); dS=Sv[1]-Sv[0]
            if t=='n': return s.arcint((X1[0],Y1[0]),(X1[1],Y1[1]))-dS
            return ((l[1]-xK)*(Y1[1]-Y1[0]) if ax==0 else 0.)-dS
        g,w=gl(24); g=(g+1)/2;w=w/2   # inner cut lines (m, b): the same number for both neighbours
        if ax==0: y=p[1]+(q[1]-p[1])*g; return float((w*(s.V(l,y)[0]-xK)).sum()*(q[1]-p[1]))
        x=p[0]+(q[0]-p[0])*g; return float((w*(x-xK)*s.H(l,x)[1]).sum()*(q[0]-p[0]))
    def cor(s,v,h):
        y=s.o[1:2]*1.
        for _ in range(40):
            x=s.V(v,y)[0]; yn=s.H(h,x)[0]; e=abs(yn[0]-y[0]); y=yn
            if e<2e-15: break
        return float(x[0]),float(y[0])
    def area(s,L,R,B,T):
        a,b,c,d=s.cor(L,B),s.cor(R,B),s.cor(R,T),s.cor(L,T); return s.edge(B,1,a,b)+s.edge(R,0,b,c)+s.edge(T,1,c,d)+s.edge(L,0,d,a)
    def crossing(s,x,y):
        if s.far: return False
        X,Y=s.fwd_mid(x,y); d=np.abs(np.hypot(X-s.th.c1.C[0],Y-s.th.c1.C[1])-s.th.c1.R) if not s.th.c1.n else np.abs(s.th.c1.frame(X,Y)[1]); m=2*s.th.gap; return any(d.min()-m<z<d.max()+m for z in (s.th.a0,s.th.W))
    def fwd_mid(s,x,y): X,Y=s.psi.fwd(x,y); M=s.th.mid(X,Y); return M[...,0],M[...,1]
    def one_rule(s,L,R,B,T,n):
        g,w=gl(n); g=(g+1)/2; w=w/2; S,T_=[z.ravel() for z in np.meshgrid(g,g,indexing='ij')]; WW=np.outer(w,w).ravel(); x=np.full_like(S,s.o[0]); y=np.full_like(S,s.o[1])
        for _ in range(16):
            l,dl=s.V(L,y);r,dr=s.V(R,y);xn=l+S*(r-l);b,db=s.H(B,xn);t,dt=s.H(T,xn);yn=b+T_*(t-b); e=max(np.abs(xn-x).max(),np.abs(yn-y).max()); x,y=xn,yn
            if e<2e-14: break
        l,dl=s.V(L,y);r,dr=s.V(R,y); al=dl+S*(dr-dl);be=db+T_*(dt-db); return x,y,WW*(r-l)*(t-b)/(1-al*be),max(0.,float(np.abs(al).max()*np.abs(be).max())),min(float((r-l).min()),float((t-b).min())),e
    def rule(s,N,c8=True):
        f=(N/24)**(1/6); o=[]; Z=STAT
        for p in s.pieces():
            arc=p[2][0] in 'no' or p[3][0] in 'no'; A=s.area(*p)
            if abs(A)<1e-13: Z['drop']+=1; Z['dropA']+=abs(A); continue
            z=s.one_rule(*p,6); nb=24 if arc else 12; cr=s.crossing(np.append(z[0],[s.cor(v,h)[0] for v in p[:2] for h in p[2:]]),np.append(z[1],[s.cor(v,h)[1] for v in p[:2] for h in p[2:]])); n=int(np.ceil(nb*f-1e-9)) if cr else nb
            x,y,W,ab,mj,e=s.one_rule(*p,n); Z['pc']+=1; Z['cross']+=cr; Z['ab']=max(Z['ab'],ab); Z['minJ']=min(Z['minJ'],mj); Z['neg']+=int((W<=0).sum()) ; Z['scale']=max(Z['scale'],abs(W.sum()-A)); o.append((x,y,W*(A/W.sum()) if c8 else W))
        if not o: return None
        x,y,W=[np.concatenate(z) for z in zip(*o)]
        if s.side=='new': x,y=s.fwd(x,y)
        return x,y,W
