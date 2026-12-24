import numpy as np
T=2*np.pi; W=0.06; tau=0.01
gx,gw=np.polynomial.legendre.leggauss(60)
wd=lambda a,b:a[0]*b[1]-a[1]*b[0]
class C:                                    # radial curve, derivatives 0..3
    def __init__(s,a0,m): s.a0=a0; s.m=m
    def r(s,p,k):
        v=s.a0*(k==0)+0*p
        for n,a,ph in s.m: v=v+a*n**k*np.cos(n*p+ph+k*np.pi/2)
        return v
    def d(s,p,k):
        from math import comb
        x=0*p;y=0*p
        for j in range(k+1):
            c=comb(k,j)*s.r(p,j); x=x+c*np.cos(p+(k-j)*np.pi/2); y=y+c*np.sin(p+(k-j)*np.pi/2)
        return np.array([x,y])
    def sec(s,p,q):                         # 1/2 int c^dc from p to q
        z=(p+q)/2+(q-p)/2*gx; return .5*(q-p)/2*np.sum(gw*wd(s.d(z,0),s.d(z,1)))
    def fr(s,p):
        a=s.d(p,1);b=s.d(p,2);L=np.hypot(*a);t=a/L
        return s.d(p,0),t,np.array([t[1],-t[0]]),wd(a,b)/L**3,L
def psi(x,k):
    a,b=x; q=1.3*a+.4;w=1.7*b-.2;A=.12
    if k==0:return A*np.sin(q*2)*np.cos(w*2)
    gx_=2*1.3*A*np.cos(2*q)*np.cos(2*w);gy=-2*1.7*A*np.sin(2*q)*np.sin(2*w)
    return np.array([gy,-gx_])
def mid(x,f,n=200):
    y=x+f(x)
    for i in range(n):
        z=x+f((x+y)/2)
        if np.max(abs(z-y))<1e-14: z=x+f((x+z)/2); break
        y=z
    return z,i
c0=C(.5,[(2,.04,.3),(3,.02,1.)])
def img(s):
    x=c0.d(s,0); y,_=mid(x,lambda m:tau*psi(m,1)); return y
N=512; S=np.arange(N)*T/N
# new curve: radial fit of image (modes<=5) + perturbation, area matched
X=img(S)
def area_img(): return c0.sec(0,T/2)+c0.sec(T/2,T)
th=np.unwrap(np.arctan2(X[1],X[0])); r=np.hypot(*X)
Bm=np.array([np.ones(N)]+[g(n*th) for n in range(1,6) for g in(np.cos,np.sin)]).T
co=np.linalg.lstsq(Bm,r,rcond=None)[0]
ms=[(n,np.hypot(co[2*n-1],co[2*n]),-np.arctan2(co[2*n],co[2*n-1])) for n in range(1,6)]+[(7,1.5e-3,.7),(4,2e-3,.2)]
A0=area_img(); a0=co[0]
f0=lambda a:C(a,ms).sec(0,T/2)+C(a,ms).sec(T/2,T)-A0
for _ in range(6): a0-=f0(a0)/(T*a0)
c1=C(a0,ms)
def foot(x,p):
    for _ in range(30):
        g=c1.d(p,0)-x; a=c1.d(p,1)
        dp=(g*a).sum(0)/((a*a).sum(0)+(g*c1.d(p,2)).sum(0)); p=p-dp
        if np.max(abs(dp))<1e-15: break
    c,t,n,k,L=c1.fr(p); return p,((x-c)*n).sum(0)
def dimg(s):
    x=c0.d(s,0); y=img(s); m=(x+y)/2; e=1e-6
    G=np.array([(psi(m+np.array([[e],[0]])*1.0 if m.ndim>1 else m+np.array([e,0]),1)-psi(m-np.array([e,0]),1))/(2*e),(psi(m+np.array([0,e]),1)-psi(m-np.array([0,e]),1))/(2*e)]).T*tau
    return np.linalg.solve(np.eye(2)-G/2,(np.eye(2)+G/2)@c0.d(s,1))
def s_of_p(p):                              # image param on the ray p
    s=p
    c,t,n,k,L=c1.fr(p)
    for _ in range(50):
        g=((img(s)-c)*t).sum(); ds=g/(dimg(s)*t).sum(); s=s-ds
        if abs(ds)<2e-16*8: break
    return s
P0=float(foot(img(0.),0.)[0]); X00=img(0.)
def Ecl(s,p):
    x0=c0.d(0.,0);x1=c0.d(s,0);y1=img(s)
    I=c0.sec(0.,s)+(.5*wd((x1+y1)/2,y1-x1)-.5*wd((x0+X00)/2,X00-x0))+tau*(psi((x1+y1)/2,0)-psi((x0+X00)/2,0))
    c=c1.d(p,0);cc=c1.d(P0,0)
    return I-c1.sec(P0,p)+.5*wd(y1,c)+.5*wd(cc,X00)
def chi(u,plateau=.4,flat=True):
    a=plateau if flat else 0.; v=np.clip((abs(u)-a)/(.95-a),0,1)
    return 1-v**3*(10-15*v+6*v*v), -30*v*v*(1-v)**2/(.95-a)*np.sign(u)
# R1,R8
p,d=foot(X,S.copy()); c,t,n,k,L=c1.fr(p); b=d+k*d*d/2
f=b*L; 
# dp/dsigma by spectral derivative of p-sigma
kk=np.fft.rfftfreq(N,1/N)*1j; dp=1+np.fft.irfft(kk*np.fft.rfft(p-S),N)
fh=np.fft.rfft(f*dp)/N; 
def Eq(s): return (fh[0].real*s+2*np.real(np.sum(fh[1:200]*(np.exp(1j*np.arange(1,200)*s)-1)/(1j*np.arange(1,200)))))
idx=range(0,N,37)
Ec=np.array([Ecl(S[i],p[i]) for i in idx]);Eqq=np.array([Eq(S[i]) for i in idx])
print("max|d|/W",abs(d).max()/W,"max|E|",abs(Ec).max())
print("R1",abs(Ec-Eqq).max()); print("R8 full turn",Ecl(T,P0+T))
E0=-np.mean([Ecl(S[i],p[i]) for i in idx])
def field(x,p0,flat=True,bad=0.):
    q,dd=foot(x,p0); c,t,n,k,L=c1.fr(q); u,v=chi(dd/W,flat=flat)
    s=s_of_p(q); y=img(s); dy=((y-c)*n).sum(); a=dy+k*dy*dy/2; E=E0+Ecl(s,q)
    return -a*u/(1+k*dd)*n+E*(1+bad)*v/W*t
def Th(x,p0,**kw): return mid(x,lambda m:field(m,p0,**kw),60)
def ThSD(x,p0,mode,**kw):                    # midpoint directly in (p,d) or (p,b)
    q,dd=foot(x,p0); k=c1.fr(q)[3]; z=np.array([q,dd if mode=='d' else dd+k*dd*dd/2])
    def g(m):
        c,t,n,k,L=c1.fr(m[0]); s=s_of_p(m[0]); y=img(s); dy=((y-c)*n).sum(); a=dy+k*dy*dy/2;E=E0+Ecl(s,m[0])
        u,v=chi(m[1]/W); J=(1+k*m[1]) if mode=='d' else 1.
        return np.array([E*v/W/(L*J),-a*u/J])
    w,i=mid(z,g,60); c,t,n,k,L=c1.fr(w[0]); dn=w[1] if mode=='d' else 2*w[1]/(1+np.sqrt(1+2*k*w[1]))
    return c+dn*n,i
def test(name,F):
    gap=max(abs(foot(F(X[:,i],p[i])[0],p[i])[1]) for i in idx)
    M=40;r0=.012; out=0;it=0
    for q0 in(.5,2.1,4.):
        c,t,n,k,L=c1.fr(q0); ce=c+.68*W*n; a=np.arange(M)*T/M
        Y=[]
        for z in a:
            y,i=F(ce+r0*np.array([np.cos(z),np.sin(z)]),q0);Y.append(y-ce);it=max(it,i)
        Z=np.fft.fft(np.array([y[0]+1j*y[1] for y in Y]))/M; m=np.fft.fftfreq(M,1/M)
        out=max(out,abs(np.pi*np.sum(m*abs(Z)**2)/(np.pi*r0**2)-1))
    print(f"{name}: gap {gap:.2e} area {out:.2e} iter {it}")
test("tool identity",lambda x,q:(x,0))
test("R2,R3 x-midpoint",Th)
test("R4 E tang 1e-3",lambda x,q:Th(x,q,bad=1e-3))
test("R5 no plateau",lambda x,q:Th(x,q,flat=False))
test("R6 (s,d) midpoint",lambda x,q:ThSD(x,q,'d'))
test("R7b (p,b) midpoint",lambda x,q:ThSD(x,q,'b'))

# arclength midpoint: s = int L dp (Gauss)
def al(p,q):
    z=(p+q)/2+(q-p)/2*gx; return (q-p)/2*np.sum(gw*np.hypot(*c1.d(z,1)))
def ThS(x,p0):
    q0,dd=foot(x,p0); k=c1.fr(q0)[3]; z=np.array([0.,dd+k*dd*dd/2])
    def p_of(s):
        q=q0+s/c1.fr(q0)[4]
        for _ in range(20):
            e=(al(q0,q)-s)/c1.fr(q)[4]; q-=e
            if abs(e)<1e-15: break
        return q
    def g(m):
        q=p_of(m[0]); c,t,n,k,L=c1.fr(q); s=s_of_p(q); y=img(s); dy=((y-c)*n).sum(); a=dy+k*dy*dy/2;E=E0+Ecl(s,q)
        u,v=chi(m[1]/W); return np.array([E*v/W,-a*u])
    w,i=mid(z,g,60); c,t,n,k,L=c1.fr(p_of(w[0])); return c+2*w[1]/(1+np.sqrt(1+2*k*w[1]))*n,i
test("R7 (arclength,b) midpoint",ThS)
