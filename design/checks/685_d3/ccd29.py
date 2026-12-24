import sympy as sp, numpy as np
from mpmath import mp, mpf, cos, pi, nsum, inf
t,a,c,b=sp.symbols('theta alpha c beta'); z=2-2*sp.cos(t); s=sp.symbols('s')
D2=lambda al,cc:-(s*(1-s/6)*(1+cc*s)+al*s**2)/((1-s/4+s**2/120)*(1+cc*s)+al*s*(1-s/6))
# P1: CCD 2 行  f'(1+7/8 cos) - (i h/8 sin) f'' = 15i/8 sin f ;  f''(1-cos/4) + (9i/4 sin) f' = 3(2cos-2) f
C,S=sp.symbols('C S'); x,y=sp.symbols('x y'); I=sp.I
sol=sp.solve([x*(1+sp.Rational(7,8)*C)-I*S/8*y-I*sp.Rational(15,8)*S, y*(1-C/4)+I*sp.Rational(9,4)*S*x-3*(2*C-2)],[x,y])
d=sp.simplify((sol[y]-D2(sp.Rational(-1,60),0).subs(s,2-2*C)).subs(S**2,1-C**2)); d=sp.simplify(sp.together(sp.expand(sp.numer(sp.together(sol[y]-D2(sp.Rational(-1,60),0).subs(s,2-2*C))))).subs({S**2:1-C**2,S**4:(1-C**2)**2}))
print('P1 差の分子',sp.simplify(d)); print('節点の値',sp.expand((1-s/4+s**2/120-s*(1-s/6)/60).subs(s,2-sp.symbols('q')).expand()))
ser=lambda e,n:sp.series(e.subs(s,z),t,0,n).removeO()
print('P2',sp.factor(sp.expand(ser(D2(a,0),8)+t**2)), ' α*:',sp.expand(ser(D2(sp.Rational(-1,60),0),10)+t**2))
print('P4',sp.expand(ser(D2(sp.Rational(-1,60),c),10)+t**2))
mp.dps=40
def sums(al,be,th,f,L=0):
    # 周期化の和（l は ±を対にして）
    sm=(2-2*cos(th))**3
    ph=lambda w:sm/w**6*(1+1j*be*w+al*w*w)
    return f(th)*ph(th)+nsum(lambda l:f(th+2*pi*l)*ph(th+2*pi*l)+f(th-2*pi*l)*ph(th-2*pi*l),[1,inf])
A=-mpf(1)/60
for be in (0,mpf(1)/10):
    e=[abs(sums(A,be,th,lambda w:-w*w)/sums(A,be,th,lambda w:1)+th*th)/th**2 for th in (mpf(1)/4,mpf(1)/8,mpf(1)/16)]
    print('P6 β',float(be),[float(mp.log(e[i]/e[i+1],2)) for i in (0,1)])
for al in (mpf(0),A):
    e=[]
    for th in (mpf(1)/2,mpf(1)/4,mpf(1)/8):
        sm=(2-2*cos(th))**3; ph=lambda w:sm/w**6*(1+al*w*w); den=sums(al,0,th,lambda w:1)
        num=nsum(lambda l:(th+2*pi*l)**4*ph(th+2*pi*l)**2+(th-2*pi*l)**4*ph(th-2*pi*l)**2,[1,inf])+th**4*ph(th)**2
        e.append(abs(1-num/den/(th**4*ph(th))))
    print('P5 α',float(al),[float(mp.log(e[i]/e[i+1],2)) for i in (0,1)])
# P3
from scipy.interpolate import BSpline
B=BSpline.basis_element(np.arange(-3,4.),extrapolate=False); B2=B.derivative(2)
B4=BSpline.construct_fast(B.t,B.c,5)
def phi(al,x,k):   # φ_α = B5 - α B5''、k 階
    ev=lambda m,x:np.nan_to_num(np.where(np.abs(x)<3,(B if m==0 else B.derivative(m))(np.clip(x,-3+1e-14,3-1e-14)),0))
    return ev(k,x)-al*ev(k+2,x)
print('φ̃ の節点',[phi(-1/60,np.array([float(j)]),0)[0] for j in (0,1,2)])
g,w=np.polynomial.legendre.leggauss(8); g=(g+1)/2; w=w/2
M=[(1,2,1.,.3),(2,-1,.4,1.1),(1,0,.5,.7)]
def psi(x,y,dx=0,dy=0):
    r=0
    for p,q,A_,f in M: r=r+A_*np.real((1j*2*np.pi*p)**dx*(1j*2*np.pi*q)**dy*np.exp(1j*(2*np.pi*(p*x+q*y)+f)))
    return r
def run(al,N):
    h=1/N; k=np.arange(N); off=np.arange(-3,4)
    def circ(row):
        A=np.zeros((N,N)); 
        for o,v in row: A[k,(k+o)%N]+=v
        return A
    V=circ([(o,phi(al,np.array([-float(o)]),0)[0]) for o in range(-2,3)])
    X,Y=np.meshgrid(k*h,k*h,indexing='ij'); F=np.linalg.solve(V,np.linalg.solve(V,psi(X,Y)).T).T
    # 節点で両側が同じ（C²）
    D=circ([(o,phi(al,np.array([-float(o)]),2)[0]) for o in range(-2,3)])/h**2
    def lines(F,ps,ps2):   # x=x_j の面：∫(η_xx+η_yy) hat_k dy
        m=np.zeros((N,N)); cx=D@F; c0=V@F
        for gg,ww in zip(g,w):
            E=circ([(o,phi(al,np.array([gg-o]),0)[0]) for o in range(-3,5)]); E2=circ([(o,phi(al,np.array([gg-o]),2)[0]) for o in range(-3,5)])/h**2
            r=ps(k*h,(k+gg)*h)-(cx@E.T)-(c0@E2.T)
            m+=ww*((1-gg)*r+gg*np.roll(r,1,axis=1))
        return m
    lap=lambda x,y:(lambda XX,YY:psi(XX,YY,2,0)+psi(XX,YY,0,2))(*np.meshgrid(x,y,indexing='ij'))
    m1=lines(F,lap,None); m2=lines(F.T,lambda x,y:lap(y,x).T,None).T
    G=(np.roll(m1,1,0)-2*m1+np.roll(m1,-1,0))/h**2+(np.roll(m2,1,1)-2*m2+np.roll(m2,-1,1))/h**2
    T=h**4*(1+60*al)/720*(psi(X,Y,8,0)+psi(X,Y,0,8))
    return np.abs(G).max(), (G*T).sum()/(T*T).sum() if abs(1+60*al)>1e-9 else np.nan
for nm,al in (('C4 α=0',0.),('α=-1/30',-1/30),('α=1/60',1/60),('CCD α=-1/60',-1/60)):
    r=[run(al,N) for N in (16,32,64,96)]; v=[q[0] for q in r]
    print('P3',nm,['%.2e'%q for q in v],'傾き',['%.2f'%(np.log(v[i]/v[i+1])/np.log(n)) for i,n in enumerate((2,2,1.5))],'式との比',['%.3f'%q[1] for q in r])
