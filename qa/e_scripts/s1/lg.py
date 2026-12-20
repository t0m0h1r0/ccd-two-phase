import numpy as np
from jump import R1,R2
from numpy.polynomial import polynomial as P
def bern(m,x):
    from math import comb
    B=[1,-0.5,1/6,0,-1/30,0,1/42]
    return sum(comb(m,k)*B[k]*x**(m-k) for k in range(m+1))
# (1) Sigma C^1 formula check: C^1 pair sums as function of theta, Jhat=h^m[u^(m)]/m!*... use D=t^m/m! per Jhat_m=h^m[u^m]  (1/m! in the coefficient)
from math import factorial
def pair_sum1(m,theta,left_counts_k=True):
    # nodes k=0 (x=0), s=theta in units of h; node k counted left of s if theta>0 or (theta==0 and left_counts_k)
    tot=0.0
    for i in range(-2,4):
        c1=0.0
        for l in (-1,1):
            j=i+l
            left=lambda n: (n*1.0<theta) if not (theta==0 and left_counts_k) else (n<=0)
            li,lj=left(i),left(j)
            if li==lj: continue
            dx=j-theta; nm=float(factorial(m))
            Dv=dx**m/nm; D1=(m*dx**(m-1)/nm if m>=1 else 0.0); D2=(m*(m-1)*dx**(m-2)/nm if m>=2 else 0.0)
            sign=1.0 if li else -1.0
            c1+=sign*(R1[l][0]*Dv+R1[l][1]*D1+R1[l][2]*D2)
        tot+=c1
    return tot
print("(1) Sum C^1 vs (15/8)(-1)^{m+1} B_m(theta)/m!  (D=t^m/m!):")
for m in range(6):
    errs=[abs(pair_sum1(m,th)-(15/8)*(-1)**(m+1)*bern(m,th)/factorial(m)*factorial(m)) for th in (0.05,0.3,0.5,0.77)]
    # note pair_sum1 uses D=t^m/m!, i.e. Jhat_m=h^m[u^m]/... compare with formula whose Jhat_m/m! factor => coefficient (15/8)(-1)^{m+1}B_m/m!
    errs2=[abs(pair_sum1(m,th)-(15/8)*(-1)**(m+1)*bern(m,th)/factorial(m)) for th in (0.05,0.3,0.5,0.77)]
    print("  m=%d: max|err| (coef B_m/m!) = %.1e"%(m,max(errs2)))
print("    theta->0+ (node k left): J1 pair-sum = %.4f ; (15/8)(theta-1/2) -> %.4f ; theta=0 node k right: %.4f ; theta=0.3: %.4f"%(pair_sum1(1,1e-9),(15/8)*(0-0.5),pair_sum1(1,0.0,left_counts_k=False),pair_sum1(1,0.3)))
# (2) 1+kLg: Lg(theta)
def hermite_deriv(s,x0,x1,d0,d1):
    # quintic Hermite on [x0,x1], data (u,u',u'') ; return derivative at s
    L=x1-x0; t=(s-x0)/L
    H=lambda t:np.array([1-10*t**3+15*t**4-6*t**5, t-6*t**3+8*t**4-3*t**5, .5*t**2-1.5*t**3+1.5*t**4-.5*t**5, 10*t**3-15*t**4+6*t**5, -4*t**3+7*t**4-3*t**5, .5*t**3-t**4+.5*t**5])
    dH=lambda t:np.array([-30*t**2+60*t**3-30*t**4, 1-18*t**2+32*t**3-15*t**4, t-4.5*t**2+6*t**3-2.5*t**4, 30*t**2-60*t**3+30*t**4, -12*t**2+28*t**3-15*t**4, 1.5*t**2-4*t**3+2.5*t**4])
    dat=np.array([d0[0],L*d0[1],L*L*d0[2],d1[0],L*d1[1],L*L*d1[2]])
    return (dH(t) @ dat)/L
def Lg(theta,W=40):
    h=1.0; xs=np.arange(-W,W+2)*h; n=len(xs); s=theta*h
    u=np.maximum(xs-s,0.0)
    # plain CCD on window: unknowns z1,z2 at interior nodes 1..n-2 ; ends use exact jets (g'=0 at far left, 1 at far right; g''=0)
    A=np.zeros((2*n,2*n)); rhs=np.zeros(2*n)
    zex=np.zeros(2*n); zex[0::2]=(xs>s).astype(float)*h
    free=list(range(1,n-1))
    M=np.zeros((2*len(free),2*len(free))); b=np.zeros(2*len(free)); pos={j:ix for ix,j in enumerate(free)}
    for ii,i in enumerate(free):
        for rowk,R in ((0,R1),(1,R2)):
            r=2*ii+rowk
            for l in (-1,0,1):
                j=i+l; cu,c1,c2=R[l]
                b[r]-=cu*u[j]
                if j in pos:
                    M[r,2*pos[j]]+=c1; M[r,2*pos[j]+1]+=c2
                else:
                    b[r]-=c1*zex[2*j]+c2*zex[2*j+1]
    z=np.linalg.solve(M,b); z1=np.zeros(n); z2=np.zeros(n); z1[0],z1[-1]=zex[0],zex[-2]
    for ii,i in enumerate(free): z1[i]=z[2*ii]; z2[i]=z[2*ii+1]
    k=int(np.floor(s/h))+W   # index of node left of s : xs[k]<=s<xs[k+1]  (xs[W]=0)
    k=W+int(np.floor(theta))
    return hermite_deriv(s,xs[k],xs[k+1],(u[k],z1[k]/h,z2[k]/h**2),(u[k+1],z1[k+1]/h,z2[k+1]/h**2))
ths=np.linspace(0.0,1.0,101)[:-1]
vals=np.array([Lg(t) for t in ths])
print("(2) Lg(theta) over theta in [0,1): min %.4f max %.4f ; max |Lg(th)+Lg(1-th)-1| = %.1e"%(vals.min(),vals.max(),max(abs(Lg(t)+Lg(1-t)-1) for t in (0.1,0.25,0.4,0.5,0.7,0.9))))
for k in (-0.999,-0.5,0.0,1.0,1e3):
    print("   k=%+.3f  min(1+k*Lg)=%.4f"%(k,(1+k*vals).min()))
