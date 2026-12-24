# Theta of the current sheet (A4): H=E(s) chi(|d|), chi C^3 (4th derivative bounded), flat |d|<=a0, zero |d|>=W, midpoint rule in x; the gap comes from the map:
# c1 = c0 + D*(cubic spline through u(mid) at nodes of spacing ~h),  gap = midpoint image of c0 against c1.
import numpy as np
from numpy.polynomial import chebyshev as Ch
def solve_tri_per(y,n):   # periodic cubic spline on uniform knots (spacing 1): M=second derivatives
    f=np.fft.rfft(y,axis=0); w=2*np.pi*np.arange(f.shape[0])/n; return np.fft.irfft(f*((2*np.cos(w)-2)/((4+2*np.cos(w))/6))[:,None],n,axis=0)
class Curve:
    """c(q)=C+R(cos,sin)(q)+ sg*D*U(q), U periodic cubic spline (None: exact circle)"""
    def __init__(s,C,R,U=None,sg=0.):
        s.C,s.R,s.sg=np.array(C),R,sg; s.n=0 if U is None else len(U); s.U=U
        if s.n: s.M=solve_tri_per(U,s.n); s.dq=2*np.pi/s.n
    def __call__(s,q):   # c, c', c'', c'''
        co,si=np.cos(q),np.sin(q); R=s.R; o=[np.stack([s.C[0]+R*co,s.C[1]+R*si],-1),np.stack([-R*si,R*co],-1),np.stack([-R*co,-R*si],-1),np.stack([R*si,-R*co],-1)]
        if s.n:
            t=(q/s.dq)%s.n; j=np.floor(t).astype(int); t=(t-j)[...,None]; j%=s.n; k=(j+1)%s.n; a,b,m,p=s.U[j],s.U[k],s.M[j],s.M[k]; v=1-t; h=1/s.dq
            o[0]=o[0]+s.sg*(v*a+t*b+((v**3-v)*m+(t**3-t)*p)/6); o[1]=o[1]+s.sg*h*(b-a+(-(3*v*v-1)*m+(3*t*t-1)*p)/6); o[2]=o[2]+s.sg*h*h*(v*m+t*p); o[3]=o[3]+s.sg*h**3*(p-m)
        return o
    def foot(s,x,y,q=None,it=8):
        q=np.arctan2(y-s.C[1],x-s.C[0]) if q is None else q
        if s.n:
            X=np.stack([x,y],-1)
            for _ in range(it):
                c,c1,c2,_=s(q); r=X-c; g=(r*c1).sum(-1); dq=g/((c1*c1).sum(-1)-(r*c2).sum(-1)); q=q+dq
                if np.abs(dq).max(initial=0.)<1e-15*8: break
        return q
    def frame(s,x,y,third=False):
        q=s.foot(x,y); c,c1,c2,c3=s(q); J=np.hypot(c1[...,0],c1[...,1]); t=c1/J[...,None]; n=np.stack([t[...,1],-t[...,0]],-1); d=(x-c[...,0])*n[...,0]+(y-c[...,1])*n[...,1]
        cr=c1[...,0]*c2[...,1]-c1[...,1]*c2[...,0]; ka=cr/J**3; kq=(c1[...,0]*c3[...,1]-c1[...,1]*c3[...,0])/J**3-3*cr*(c1*c2).sum(-1)/J**5
        return q,d,t,n,J,ka,kq/J
class PC:   # piecewise Chebyshev in q
    def __init__(s,br,co): s.b,s.c=np.asarray(br),np.asarray(co)
    def __call__(s,q):
        q=np.where(q>s.b[-1],q-2*np.pi,np.where(q<s.b[0],q+2*np.pi,q)); j=np.clip(np.searchsorted(s.b,q,side='right')-1,0,len(s.b)-2); a,b=s.b[j],s.b[j+1]; t=2*(q-a)/(b-a)-1; c=s.c[j]; u=v=0*t
        for k in range(c.shape[-1]-1,0,-1): u,v=c[...,k]+2*t*u-v,u
        return c[...,0]+t*u-v
class Theta:
    DEG=14
    def __init__(s,psi,curve0,curve1,a0,W,span,extra):
        """psi: midpoint map (x,y)->(x1,y1); curve0 its source curve; curve1 the target curve; span=(q0,q1), extra: extra break points in q"""
        s.c1,s.a0,s.W=curve1,a0,W; nd=2*np.pi/max(curve0.n,curve1.n); j=np.concatenate([[-np.pi],np.arange(np.floor(-np.pi/nd)+1,np.ceil(np.pi/nd))*nd,[np.pi]]); br=np.array(sorted(set(np.round(np.concatenate([j,[e for e in extra if j[0]<e<j[-1]]]),13)))); br=br[np.concatenate([[True],np.diff(br)>1e-6])]; z=np.cos(np.pi*(np.arange(s.DEG+1)+.5)/(s.DEG+1))
        q=(br[:-1,None]+(br[1:]-br[:-1])[:,None]*(z+1)/2).ravel(); p=q.copy()
        for _ in range(12):
            c=curve0(p)[0]; X,Y=psi(c[:,0],c[:,1]); f=curve1.foot(X,Y); p=p+(np.remainder(q-f+np.pi,2*np.pi)-np.pi)
            if np.abs(np.remainder(q-f+np.pi,2*np.pi)-np.pi).max()<1e-14: break
        c=curve0(p)[0]; X,Y=psi(c[:,0],c[:,1]); _,d,_,_,J,ka,_=curve1.frame(X,Y); al=d+ka*d*d/2; s.gap=np.abs(d).max(); s.gres=np.abs(np.remainder(q-f+np.pi,2*np.pi)-np.pi).max()
        V=np.linalg.inv(np.polynomial.chebyshev.chebvander(z,s.DEG)); A=(V @ al.reshape(-1,len(z)).T).T; B=(V @ (al*J).reshape(-1,len(z)).T).T; hw=(br[1:]-br[:-1])/2
        Ei=np.array([Ch.chebint(b)*w for b,w in zip(B,hw)]); Ei[:,0]-=np.array([Ch.chebval(-1.,e) for e in Ei]); inc=np.array([Ch.chebval(1.,e) for e in Ei]); cum=np.concatenate([[0],np.cumsum(inc)]); s.close=cum[-1]; cum=cum[:-1]; m=np.argmin(np.abs(br[:-1]-np.pi/2)); Ei[:,0]+=cum-cum[m]
        s.al=PC(br,A); s.E=PC(br,Ei); s.dal=PC(br,np.array([np.pad(Ch.chebder(a),(0,1))/w for a,w in zip(A,hw)])); s.tail=np.abs(A[:,-2:]).max()/max(s.gap,1e-300)
    def chi(s,d):   # value and two derivatives in d
        L=s.W-s.a0; v=np.clip((np.abs(d)-s.a0)/L,0.,1.); sg=np.sign(d); return 1-v**4*(35-84*v+70*v*v-20*v**3),-140*v**3*(1-v)**3*sg/L,-420*v*v*(1-v)**2*(1-2*v)/L**2
    def vel(s,x,y,jac=False):
        r=np.hypot(x-s.c1.C[0],y-s.c1.C[1])-s.c1.R; m=np.abs(r)<s.W+.2; V=np.zeros(x.shape+(2,)); A=np.zeros(x.shape+(2,2)) if jac else None
        if not m.any(): return (V,A)
        q,d,t,n,J,ka,ks=s.c1.frame(x[m],y[m]); ch,c1,c2=s.chi(d); E,al=s.E(q),s.al(q); g=1+ka*d; Vt,Vn=E*c1,-al*ch/g; V[m]=Vt[:,None]*t+Vn[:,None]*n
        if jac:
            da=s.dal(q)/J; st=(al*c1+ka*Vn)/g; sn=(-da*ch/g+al*ch*ks*d/g**2-ka*Vt)/g; dt=E*c2; dn=-al*c1/g+al*ch*ka/g**2
            A[m]=(st[:,None]*t+sn[:,None]*n)[:,:,None]*t[:,None,:]+(dt[:,None]*t+dn[:,None]*n)[:,:,None]*n[:,None,:]
        return V,A
    def mid(s,x,y):
        X=np.stack([x,y],-1); M=X.copy()
        for i in range(30):
            V,_=s.vel(M[...,0],M[...,1]); Mn=X+V/2; e=np.abs(Mn-M).max(initial=0.); M=Mn; s.it=max(getattr(s,'it',0),i)
            if e<3e-13: break   # contraction rate < 1e-2 (gate): the next step is round-off
        return M
    def fwd(s,x,y,jac=False):
        M=s.mid(x,y); V,A=s.vel(M[...,0],M[...,1],jac); X=2*M-np.stack([x,y],-1)
        if not jac: return X[...,0],X[...,1]
        return X[...,0],X[...,1],cay(A)
def cay(A):   # (1-A/2)^-1 (1+A/2)
    a,b,c,d=[A[...,i,j]/2 for i in (0,1) for j in (0,1)]; D=(1-a)*(1-d)-b*c
    return np.stack([np.stack([((1-d)*(1+a)+b*c)/D,((1-d)*b+b*(1+d))/D],-1),np.stack([(c*(1+a)+(1-a)*c)/D,(c*b+(1-a)*(1+d))/D],-1)],-2)
class Psi:
    def __init__(s,vel,D): s.vel,s.a=vel,D/2
    def mid(s,x,y):   # Newton for X=x+a u(X)
        X,Y=x+0.*y,y+0.*x; a=s.a
        for _ in range(9):
            u,v,ux,uy,vx,vy=s.vel(X,Y); r,q=x+a*u-X,y+a*v-Y; A,B,C,E=1-a*ux,-a*uy,-a*vx,1-a*vy; D=A*E-B*C; dx,dy=(E*r-B*q)/D,(A*q-C*r)/D; X,Y=X+dx,Y+dy
            if max(np.abs(dx).max(initial=0.),np.abs(dy).max(initial=0.))<4e-9: break
        u,v=s.vel(X,Y)[:2]; return x+a*u,y+a*v
    def fwd(s,x,y,jac=False):
        X,Y=s.mid(x,y)
        if not jac: return 2*X-x,2*Y-y
        u,v,ux,uy,vx,vy=s.vel(X,Y); A=2*s.a*np.stack([np.stack([ux,uy],-1),np.stack([vx,vy],-1)],-2); return 2*X-x,2*Y-y,cay(A)
def area(c):   # signed area of a closed Curve (12-point Gauss per interval)
    g,w=np.polynomial.legendre.leggauss(12); n=c.n or 64; h=2*np.pi/n; q=(np.arange(n)[:,None]+(g+1)/2)*h; p,d=c(q)[:2]; p=p-c.C; return float((w*h/4*(p[...,0]*d[...,1]-p[...,1]*d[...,0])).sum())
def make(ph,vel,D,a0,W,side):
    """side 'new': step n-1 -> n (target = the exact circle, source curve = circle - D*spline(u)); side 'old': step n -> n+1 (source = circle, target = circle + D*spline(u)); the spline is corrected by a constant normal shift so that the areas agree"""
    C,R=ph.c,ph.r; n=int(round(2*np.pi*R)); qn=2*np.pi*np.arange(n)/n; co,si=np.cos(qn),np.sin(qn); X,Y=C[0]+R*co,C[1]+R*si; sg=1. if side=='old' else -1.; mx,my=X,Y
    for _ in range(14): u,v=vel(mx,my)[:2]; mx,my=X+sg*D/2*u,Y+sg*D/2*v
    U=np.stack([u,v],-1); cir=Curve(C,R); beta=0.
    for _ in range(4): mov=Curve(C,R,U,sg*D); e=(area(mov)-np.pi*R*R)/(2*np.pi*R); beta-=e; U=U-sg*e/D*np.stack([co,si],-1)
    mov=Curve(C,R,U,sg*D); c0,c1=(mov,cir) if side=='new' else (cir,mov); psi=Psi(vel,D); z=np.linspace(-np.pi,np.pi,int(400*R)+1); mc=np.stack(psi.mid(*c0(z)[0].T),-1); ex=[]
    for k in (0,1):
        f=np.floor(mc[:,k])
        for i in np.nonzero(np.diff(f))[0]: l=max(f[i],f[i+1]); ex.append(z[i]+(z[i+1]-z[i])*(l-mc[i,k])/(mc[i+1,k]-mc[i,k]))
    T=Theta(psi.fwd,c0,c1,a0,W,(-np.pi,np.pi),ex); T.beta=beta; return psi,T,c0,c1
