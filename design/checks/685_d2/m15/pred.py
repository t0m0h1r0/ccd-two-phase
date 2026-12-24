# leading term: P+ - P- = -(h^5/60) Int rho d_x^6 psi sgn(u) E(|tau u|/h), E(s)=s^3/6 - sum_{nodes r_i<s} w_i (s-r_i)^2/2 ; no node in the strip -> -(h^2 tau^3/360) Int rho d_x^6psi u^3
import numpy as np
K=2*np.pi
g,w=np.polynomial.legendre.leggauss(12); g=(g+1)/2; w=w/2
def E(s): s=np.asarray(s); return s**3/6-sum(wi*np.maximum(s-gi,0)**2/2 for gi,wi in zip(g,w))
assert abs(E(1.0))<1e-15 and abs(E(.005)-.005**3/6)<1e-20
def tg(x,y,A=1.0):   # psi=A sin sin/K : u=psi_y, v=-psi_x, psi_x6, psi_y6
    s,c,S,C=np.sin(K*x),np.cos(K*x),np.sin(K*y),np.cos(K*y); return A*s*C,-A*c*S,-A*K**5*s*S,-A*K**5*s*S
def terms(x,y,W,h,tau,f):
    u,v,p6x,p6y=f(x,y); F=lambda a:np.sign(a)*E(np.abs(a)*tau/h)
    # y-momentum: -(1/60)h^5 p6x F(u);   x-momentum: +(1/60) h^5 p6y F(v)
    lead=np.array([(W*p6y*v**3).sum(),-(W*p6x*u**3).sum()])
    return lead*h**2*tau**3/360, np.array([(W*p6y*F(v)).sum(),-(W*p6x*F(u)).sum()])*h**5/60, lead
def disc(c,R,t,nu=.01,nr=400,nt=1200,ns=200):
    r,wr=np.polynomial.legendre.leggauss(nr); r=(r+1)/2*R; wr=wr/2*R; th=np.arange(nt)*2*np.pi/nt
    r,th=np.meshgrid(r,th,indexing="ij"); W=(wr[:,None]*r*2*np.pi/nt).ravel(); x=(c[0]+r*np.cos(th)).ravel(); y=(c[1]+r*np.sin(th)).ravel()
    dt=t/ns; a=lambda s:np.exp(-2*nu*K*K*s)
    for k in range(ns if t else 0):
        s=k*dt; U=lambda x,y,s:tg(x,y,a(s))[:2]
        k1=U(x,y,s);k2=U(x+dt/2*k1[0],y+dt/2*k1[1],s+dt/2);k3=U(x+dt/2*k2[0],y+dt/2*k2[1],s+dt/2);k4=U(x+dt*k3[0],y+dt*k3[1],s+dt)
        x=x+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); y=y+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
    return x,y,W,a(t)
if __name__=="__main__":
    G=(np.arange(720)+.5)/720; X,Y=np.meshgrid(G,G,indexing="ij"); print("box TG lead (0)",terms(X.ravel(),Y.ravel(),1/720**2,1/24,1.8/24**2,tg)[2])
    for nm,c,R,T,Ns in (("thmA",(.5473,.5119),.26,.075,(24,36,48,60)),("colT",(.60,.55),.25,.1,(24,36,48))):
        for q in (0,.25,.5,1):
            x,y,W,A=disc(c,R,q*T); f=lambda x,y:tg(x,y,A)
            for N in Ns:
                h=1/N; tau=1.8*h*h if nm=="thmA" else T/{24:32,36:72,48:128}[N]; a,b,l=terms(x,y,W,h,tau,f); d=np.hypot(*f(x,y)[:2]).max()*tau/h
                # total = sum_alpha rho_alpha Int_alpha = (rho_L-rho_H) Int_drop (box is 0)
                if N==Ns[0]: print(nm,"t/T",q,"Int over drop (x,y)",np.round(l,2))
                print(f"   N{N} max d/h {d:.3f} no-node {-.99*a}  with nodes {-.99*b}")
    # test field for G: psi=(1/K) sin X (sin Y + b cos 3Y), b=1/4
    b=.25
    def fx(x,y):
        s,c=np.sin(K*x),np.cos(K*x); B=np.sin(K*y)+b*np.cos(3*K*y); Bp=np.cos(K*y)-3*b*np.sin(3*K*y); B6=-np.sin(K*y)-729*b*np.cos(3*K*y); return s*Bp,-c*B,-K**5*s*B,K**5*s*B6
    um=np.abs(fx(X,Y)[0]).max(); print("max|u|",um,"max|v|",np.abs(fx(X,Y)[1]).max(),"lead",terms(X.ravel(),Y.ravel(),1/720**2,1/24,1e-4,fx)[2],"exact y",-K**3*3*np.pi**2*b/2)
    for dh in (.008,.03,.06):
        for N in (12,24,48):
            h=1/N; tau=dh*h/um; a,e,_=terms(X.ravel(),Y.ravel(),1/720**2,h,tau,fx); print(f"test d/h {dh} N{N} no-node y {a[1]:.4e}  with nodes y {e[1]:.4e} x {e[0]:.1e}")
