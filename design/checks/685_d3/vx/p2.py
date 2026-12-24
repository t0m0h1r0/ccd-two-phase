# old rule in form P1: Gauss points taken in the coordinates BEFORE the previous step (x0,y0), then carried by Phi_prev.
# Phi_prev from the generating function of o3.Gen: x0 = x' - D e0 + a g(u) g'(v),  y' = y0 + D e1 + a g'(u) g(v),  u=x'-p, v=y0+q
import numpy as np
from o3 import gam,dgam,gl
TH=None   # (delta, W, kappa): previous Theta, added to the generating function: G_T = delta S(x') chi(rho/W), S=sin(kappa(x'-X0'))/kappa, rho = signed distance of (x',y0+D e1) to the circle
def ddg(t): t=np.asarray(t,float)%2.; t=np.where(t>=2.,0.,t); u=t%1.; return np.where(t<1,1.,-1.)*(24*u-12)
def thd(m,x,y0):   # G_x,G_y,G_xx,G_xy,G_yy of the Theta part; frame data m.C=(X0,Y0,R,sw)
    if TH is None: z=0*(x+y0); return z,z,z,z,z
    dl,W,ka=TH; X0,Y0,R,sw=m.C; X=x-X0; Y=y0+m.ty-Y0; r=np.hypot(X,Y); u=(r-R)/W; ins=np.abs(u)<1; q=np.where(ins,1-u*u,0.); ch=q**3; c1=-6*u*q*q/W; c2=(-6*q*q+24*u*u*q)/W**2
    rx,ry=X/r,Y/r; rxx,rxy,ryy=ry*ry/r,-rx*ry/r,rx*rx/r; S,S1,S2=dl*np.sin(ka*X)/ka,dl*np.cos(ka*X),-dl*ka*np.sin(ka*X)
    return S1*ch+S*c1*rx, S*c1*ry, S2*ch+2*S1*c1*rx+S*(c2*rx*rx+c1*rxx), S1*c1*ry+S*(c2*rx*ry+c1*rxy), S*(c2*ry*ry+c1*ryy)
class P1:
    def __init__(s,D,e0,e1,c): s.a=D*c/24; s.p=D*e0/2; s.q=D*e1/2; s.tx=D*e0; s.ty=D*e1
    def xp(s,x0,y0):
        x=x0+s.tx
        for _ in range(5): x=x0+s.tx-s.a*gam(x-s.p)*dgam(y0+s.q)-thd(s,x,y0)[1]
        return x
    def yp(s,x,y0): return y0+s.ty+s.a*dgam(x-s.p)*gam(y0+s.q)+thd(s,x,y0)[0]
    def d(s,x,y0): u,v=x-s.p,y0+s.q; t=thd(s,x,y0); return s.a*ddg(u)*gam(v)+t[2],1+s.a*dgam(u)*dgam(v)+t[3],s.a*gam(u)*ddg(v)+t[4]   # alpha,beta,gamma
def rule1(ph,K,D,e,c,n,cut):
    m=P1(D,e[0],e[1],c); m.C=(ph.c[0],ph.c[1],ph.r,0); i,k=K; X0,Y0=ph.c; R=ph.r; full=ph.full(*K); sg=1. if k+.5>Y0 else -1.
    arc=lambda x:Y0+sg*np.sqrt(R*R-(x-X0)**2); darc=lambda x:-sg*(x-X0)/np.sqrt(R*R-(x-X0)**2)
    # vertical family: ('c',X): x'=X ; ('s',x0): x0 const.   horizontal: ('c',Y): y'=Y ; ('s',y0) ; ('a',): the circle
    def vx(l,y0): 
        if l[0]=='s': return np.full_like(y0,l[1]),0*y0
        u=l[1]-m.p; t=thd(m,l[1],y0); return l[1]-m.tx+m.a*gam(u)*dgam(y0+m.q)+t[1], m.a*gam(u)*ddg(y0+m.q)+t[4]
    def hy(l,x0):
        if l[0]=='s': return np.full_like(x0,l[1]),0*x0
        y=(l[1] if l[0]=='c' else k+.5)-m.ty+0*x0
        for _ in range(8):
            x=m.xp(x0,y); y=(l[1] if l[0]=='c' else arc(x))-m.ty-m.a*dgam(x-m.p)*gam(y+m.q)-thd(m,x,y)[0]
        al,be,ga=m.d(x,y); r=((darc(x) if l[0]=='a' else 0.)-al)/be; return y,r/(be+ga*r)
    V=[(i,('c',float(i))),(i+1,('c',i+1.))]+[(j+m.tx,('s',float(j))) for j in range(i-1,i+3) if i<j+m.tx<i+1]; H=[(k,('c',float(k))),(k+1,('c',k+1.))]+[(j+m.ty,('s',float(j))) for j in range(k-1,k+3) if k<j+m.ty<k+1]
    if cut:
        V+=[(j+m.p,('c',j+m.p)) for j in range(i-1,i+3) if i<j+m.p<i+1]; H+=[(j-m.q+m.ty,('s',j-m.q)) for j in range(k-1,k+3) if k<j-m.q+m.ty<k+1]
    H=[h for _,h in sorted(H)]
    if not full:
        for h in H:      # crossings circle / horizontal line -> straight cut x0=const through the crossing
            for sd in (-1,1):
                y1=h[1]+(m.ty if h[0]=='s' else 0.); q=R*R-(y1-Y0)**2
                if q<-.2: continue
                x=X0+sd*max(q,0.)**.5; ok=True
                for _ in range(80):
                    if h[0]=='s': y1=float(m.yp(np.array(x),h[1]))
                    q=R*R-(y1-Y0)**2
                    if q<0: ok=False; break
                    x=X0+sd*q**.5
                if not ok or not i<x<i+1 or (y1-Y0)*sg<0: continue
                y0=h[1] if h[0]=='s' else y1-m.ty
                if h[0]=='c':
                    for _ in range(12): y0=y1-m.ty-m.a*float(dgam(x-m.p))*float(gam(y0+m.q))-float(thd(m,x,y0)[0])
                V.append((x,('s',x-m.tx+m.a*float(gam(x-m.p))*float(dgam(y0+m.q))+float(thd(m,x,y0)[1]))))
    V=[v for _,v in sorted(V,key=lambda t:t[0])]
    g,w=gl(n); g=(g+1)/2; w=w/2; S,T=np.meshgrid(g,g,indexing='ij'); S,T=S.ravel(),T.ravel(); WW=np.outer(w,w).ravel(); X=[];Y=[];W=[]
    for L,Rr in zip(V[:-1],V[1:]):
        for b,t in zip(H[:-1],H[1:]):
            B_,T_=b,t
            if not full:
                ym=np.array([hy(b,np.zeros(1))[0][0]]); xm=.5*(vx(L,ym)[0]+vx(Rr,ym)[0]); yb,yt,ya=hy(b,xm)[0][0],hy(t,xm)[0][0],hy(('a',),xm)[0][0]
                below=(sg>0)==ph.inn    # phase lies below the arc (in y)
                if below:
                    if ya<=yb: continue
                    if ya<yt: T_=('a',)
                else:
                    if ya>=yt: continue
                    if ya>yb: B_=('a',)
            y=np.full_like(S,float(np.mean([hy(B_,np.array([i+.5-m.tx]))[0][0],hy(T_,np.array([i+.5-m.tx]))[0][0]]))) if not (full is False and 'a' in (B_[0],T_[0])) else np.full_like(S,k+.5-m.ty)
            for _ in range(9):
                l,dl=vx(L,y); r,dr=vx(Rr,y); x=l+S*(r-l); bo,dbo=hy(B_,x); to,dto=hy(T_,x); y=bo+T*(to-bo)
            l,dl=vx(L,y); r,dr=vx(Rr,y); J=(r-l)*(to-bo)/(1-(dl+S*(dr-dl))*(dbo+T*(dto-dbo))); xx=m.xp(x,y); X.append(xx); Y.append(m.yp(xx,y)); W.append(WW*J)
    if not X: return None
    X,Y,W=map(np.concatenate,(X,Y,W)); q=np.abs(W)>0; return X[q],Y[q],W[q]
