import numpy as np
from math import comb, factorial
def B(n,t):  # centered cardinal B-spline degree n
    x=np.asarray(t,float)+(n+1)/2
    s=sum((-1)**j*comb(n+1,j)*np.where(x-j>0,x-j,0.0)**n for j in range(n+2))
    return s/factorial(n)
g,w=np.polynomial.legendre.leggauss(10); g=(g+1)/2; w=w/2
def per(n,shift,t,th):   # sum_s B_n(t-shift-s) e^{i th s}
    return sum(B(n,t-shift-s)*np.exp(1j*th*s) for s in range(-6,7))
def solve(N,k,S=True,R=True):
    h=1/N; th=2*np.pi*np.array(k)*h
    X,Y=np.meshgrid(g,g,indexing='ij'); W=np.outer(w,w)*h*h
    vel=[]  # (ux,uy,div,  trace x0, x1, y0, y1)
    if S:
        a=per(5,0,g,th[0]); b=per(4,.5,g,th[1]); da=(per(4,-.5,g,th[0])-per(4,.5,g,th[0]))/h
        vel.append((np.outer(a,b),0*X,np.outer(da,b)))
        a2=per(4,.5,g,th[0]); b2=per(5,0,g,th[1]); db=(per(4,-.5,g,th[1])-per(4,.5,g,th[1]))/h
        vel.append((0*X,np.outer(a2,b2),np.outer(a2,db)))
    tr=[(None,)]*len(vel); J=[[0,0] for _ in vel]
    if R:
        one=np.ones_like(X)
        for (ux,uy,d,jx,jy) in [(1-X,0*X,-one/h, -1, 0),(X,0*X,one/h, np.exp(-1j*th[0]),0),
                                (0*X,1-Y,-one/h,0,-1),(0*X,Y,one/h,0,np.exp(-1j*th[1]))]:
            vel.append((ux,uy,d)); J.append([jx,jy])
    n=len(vel)
    ip=lambda a,b: np.sum(W*np.conj(a)*b)
    M=np.array([[ip(vel[i][0],vel[j][0])+ip(vel[i][1],vel[j][1]) for j in range(n)] for i in range(n)])
    Q=[]
    if S: Q.append(np.outer(per(4,.5,g,th[0]),per(4,.5,g,th[1])))
    if R: Q.append(np.ones_like(X)+0j)
    D=np.array([[ip(q,vel[j][2]) for j in range(n)] for q in Q])
    Jm=np.zeros((2 if R else 0,n),complex)
    if R:
        for f in range(2):
            # face average of quasi-periodic multiplier mode (constant on face)
            for j in range(n): Jm[f,j]=J[j][f]*h
    C=np.vstack([D,Jm])
    # exact fields
    K=2*np.pi*np.array(k); ph=np.exp(1j*(K[0]*X*h+K[1]*Y*h))
    psi=1.0; u=np.array([1j*K[1],-1j*K[0]])/np.linalg.norm(K); P=1.0
    f=[(u[c]+1j*K[c]*P)*ph for c in (0,1)]
    F=np.array([ip(vel[i][0],f[0])+ip(vel[i][1],f[1]) for i in range(n)])
    nc=C.shape[0]
    A=np.block([[M,-C.conj().T*np.r_[np.ones(len(Q)),-np.ones(nc-len(Q))]],[C,np.zeros((nc,nc))]])
    sol=np.linalg.solve(A,np.r_[F,np.zeros(nc)]); c=sol[:n]; mu=sol[n:]
    uh=[sum(c[j]*vel[j][cc] for j in range(n)) for cc in (0,1)]
    err=np.sqrt(sum(ip(uh[cc]-u[cc]*ph,uh[cc]-u[cc]*ph).real for cc in (0,1))*N*N)
    out={'u':err,'sv':np.linalg.cond(A)}
    if R:
        lam=mu[len(Q):]
        pf=[np.sum(w*np.exp(1j*K[1]*g*h)), np.sum(w*np.exp(1j*K[0]*g*h))]
        out['lam']=max(abs(lam[0]-pf[0]),abs(lam[1]-pf[1]))
        ph_=sum(mu[i]*Q[i] for i in range(len(Q)))
        out['pbar']=abs(np.sum(W*ph_)-np.sum(W*ph))/(h*h)
        out['pL2']=np.sqrt(np.sum(W*abs(ph_-ph)**2).real*N*N)
    sv=np.linalg.svd(C @ np.linalg.solve(M,C.conj().T),compute_uv=False)
    return out
for k in [(1,2),(2,3)]:
    print("k",k)
    prev=None
    for N in (8,16,32,64):
        a=solve(N,k); s=solve(N,k,R=False); r=solve(N,k,S=False)
        print(f" N={N:3d} uErr S+R {a['u']:.2e}  S {s['u']:.2e}  R {r['u']:.2e} | lam {a['lam']:.2e} pbar {a['pbar']:.2e} p_h L2 {a['pL2']:.2e} | RTonly lam {r['lam']:.2e} | cond {a['sv']:.1e}")
