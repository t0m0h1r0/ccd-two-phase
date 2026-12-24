import numpy as np
rng=np.random.default_rng(1); D=40
def pr(k):
    q,_=np.linalg.qr(rng.normal(size=(D,k))); return q@q.T
m1=m2=m3=0; ctrl=1e9
for _ in range(300):
    Pn,Pm,P=(pr(rng.integers(5,30)) for _ in range(3)); I=np.eye(D)
    wn,wm,w1,a,yy=(rng.normal(size=D) for _ in range(5)); yn=Pn@a; ym=Pm@yy; y1=P@(2*ym-yn)
    for c in(0,1):
        cm=Pm@wm if c==0 else wm
        cn=Pn@wn;c1=P@w1;u=yn-cn;e=ym-cm;u1=y1-c1;x=2*e-u;b=2*cm-cn-c1;Q=I-P
        s=u@u+e@e+b@b
        A1=(u@u+4*(e-u)@e+2*x@(P@b)+(P@b)@(P@b)-(Q@x)@(Q@x)-u1@u1)/s
        Gm=wm-Pm@wm;Gn=wn-Pn@wn
        A2=(4*(e-u)@e+2*x@(P@b)-(4*((ym-yn)-(wm-wn))@e+2*x@(P@(2*wm-wn-w1))+4*u@Gm+4*(Q@x)@Gm-2*(Q@x)@Gn))/s
        A3=np.linalg.norm(u1+u-(2*e+P@b-Q@x))/s**.5
        if c==0: m1=max(m1,abs(A1));m2=max(m2,abs(A2));m3=max(m3,A3)
        else: ctrl=min(ctrl,abs(A2))
print('A1 %.1e A2 %.1e A3 %.1e  control(A2,c_m=w_m) min %.1e'%(m1,m2,m3,ctrl))
import sympy as sp
t,X,Y=sp.symbols('t x y'); psi=sp.sin(X+t)*sp.cos(2*Y-t/2)+sp.Rational(1,3)*sp.cos(2*X-Y+2*t)
U=sp.Matrix([sp.diff(psi,Y),-sp.diff(psi,X)])
Dt=lambda F:sp.diff(F,t)+sp.Matrix([sum(U[j]*sp.diff(F[i],(X,Y)[j]) for j in(0,1)) for i in(0,1)])
Ut=sp.diff(U,t); DU=Dt(U); S=(Dt(DU)+sp.Matrix([sum(Ut[j]*sp.diff(U[i],(X,Y)[j]) for j in(0,1)) for i in(0,1)]))/8
def f(F):
    g=[sp.lambdify((t,X,Y),c) for c in F]
    return lambda T,p: np.array([np.broadcast_to(h(T,p[0],p[1]),p[0].shape) for h in g])
u,d,s=f(U),f(DU),f(S)
Xn=rng.uniform(0,6,size=(2,200)); t0=.3; R=[]
for tau in(.08,.04,.02,.01):
    Xm=Xn.copy();X1=Xn.copy()
    for _ in range(200): Xm=Xn+tau/2*u(t0,(Xn+Xm)/2); X1=Xn+tau*u(t0+tau/2,(Xn+X1)/2)
    b1=2*(u(t0+tau/2,Xm)-u(t0,Xn))-tau*d(t0+tau/2,Xm); b2=2*u(t0+tau/2,Xm)-u(t0,Xn)-u(t0+tau,X1)
    T=2*tau**2*s(t0,Xn); R.append([np.linalg.norm(v) for v in(b1+T,b2+T,b1,b2)])
R=np.array(R); print('slopes B1 B2 ctrl1 ctrl2\n',np.log2(R[:-1]/R[1:]))
