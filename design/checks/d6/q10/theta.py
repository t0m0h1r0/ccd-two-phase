import numpy as np
a,b=1.,.6
X=lambda p:np.array([a*np.cos(p),b*np.sin(p)]);d1=lambda p:np.array([-a*np.sin(p),b*np.cos(p)]);d2=lambda p:np.array([-a*np.cos(p),-b*np.sin(p)])
def nn(p): d=d1(p);L=np.hypot(*d);return np.array([d[1],-d[0]])/L,L,d
def geo(p):
    n,L,d=nn(p);k=(d[0]*d2(p)[1]-d[1]*d2(p)[0])/L**3   # outward n: J=L(1+k t)
    return n,L,k
t0=lambda p,e:e*(.5*np.sin(3*p)+.3*np.cos(40*p)); t1=lambda p,e:e*(-.4*np.cos(3*p+.2)+.35*np.sin(40*p+.5))
area=lambda p,t:geo(p)[1]*(t+geo(p)[2]*t*t/2)
def foot(x,p):
    for _ in range(30):
        r=x-X(p);d=d1(p);f=(r*d).sum(0);df=(r*d2(p)).sum(0)-(d*d).sum(0);p=p-f/df
    n,_,_=geo(p);return p,((x-X(p))*n).sum(0)
def step(p,e,Fp):
    n,_,_=geo(p);x=X(p)+n*t0(p,e);y=x.copy()
    for _ in range(60):
        q,t=foot((x+y)/2,p);n,L,k=geo(q);y=x+n*Fp(q)/(L*(1+k*t))
    q,t=foot(y,p);return np.max(np.abs(t-t1(q,e)))
p=np.linspace(0,2*np.pi,777,endpoint=False)+.003
for nm,f in(('area',lambda e:(lambda q:area(q,t1(q,e))-area(q,t0(q,e)))),('len',lambda e:(lambda q:geo(q)[1]*(t1(q,e)-t0(q,e))))):
    r=[step(p,e,f(e)) for e in(1e-2,1e-3,1e-4)];print(nm,r,np.log10(np.array(r[:-1])/r[1:]))
e=1e-3;g=lambda q:area(q,t1(q,e))-area(q,t0(q,e))
xg,wg=np.polynomial.legendre.leggauss(12);out=[]
for M in(200,400,800,1600):
    s=np.linspace(0,2*np.pi,M+1);H=s[1];I=(g(s[:-1,None]+H*(1+xg)/2)*wg).sum(1)*H/2
    def Fp(q):
        q=q%(2*np.pi);i=np.minimum((q/H).astype(int),M-1);u=q/H-i
        return I[i]/H*6*u*(1-u)+g(s[i])*(1-4*u+3*u*u)+g(s[i+1])*(3*u*u-2*u)
    out.append(step(p,e,Fp)/e)
print('hermite',out,np.log2(np.array(out[:-1])/out[1:]))
