import numpy as np, scipy.linalg as sl
from numpy.polynomial.legendre import leggauss
def run(a,b,inside,M,N=1024,Nt=512,Nr=60):
    cF=np.sqrt(a*a-b*b)
    # arclength uniform nodes
    tt=np.linspace(0,2*np.pi,200001);sp=np.hypot(a*np.sin(tt),b*np.cos(tt))
    S=np.concatenate([[0],np.cumsum((sp[1:]+sp[:-1])/2*np.diff(tt))]);L=S[-1]
    s=np.arange(N)*L/N;t=np.interp(s,S,tt)
    for _ in range(6):   # Newton 精密化
        sv=np.interp(t,tt,S);t=t-(sv-s)/np.hypot(a*np.sin(t),b*np.cos(t))
    # 積分は Gauss–Legendre（弧長の長さは数値積分で精度 1e-9 程度）
    k=2*np.pi*np.fft.fftfreq(N,L/N)
    basis=[(m,ph) for m in range(1,M+1) for ph in (1,1j)]
    def f(m,z,d=0):
        if inside:
            cc=np.zeros(m+1);cc[m]=1
            for _ in range(d): cc=np.polynomial.chebyshev.chebder(cc)*(1.0/cF) if False else np.polynomial.chebyshev.chebder(cc)
            return np.polynomial.chebyshev.chebval(z/cF,cc)/cF**d
        q=np.sqrt(z-cF+0j)*np.sqrt(z+cF+0j);zeta=(z+q)/cF
        g=zeta**(-m)
        if d==0: return g
        if d==1: return -m*g/q
        return m*g*(m/q**2+z/q**3)
    # 求積
    xg,wg=leggauss(Nr);th=(np.arange(Nt)+.5)*2*np.pi/Nt;wt=2*np.pi/Nt
    if inside: rho=(xg+1)/2;wr=wg/2;jac=lambda r:r*a*b       # dA=ab r dr dt
    else:      u=(xg+1)/2;rho=1/u;wr=wg/2;jac=lambda r:r*a*b   # ρ=1/u: dρ=du/u²
    R,T=np.meshgrid(rho,th,indexing='ij')
    Z=R*(a*np.cos(T)+1j*b*np.sin(T))
    W=(wr[:,None]*wt)*jac(R)*(1 if inside else (1/ (1/R)**2)*0+R**2)  # 外側：dρ = ρ² du → 重み wr*ρ²
    if inside: W=(wr[:,None]*wt)*R*a*b
    else: W=(wr[:,None]*wt)*R*a*b*R**2
    n=len(basis)
    F1=np.array([ph*f(m,Z,1) for m,ph in basis]);F2=np.array([ph*f(m,Z,2) for m,ph in basis])
    Wf=W.ravel()
    A1=F1.reshape(n,-1);A2=F2.reshape(n,-1)
    E=np.real((A1*Wf) @ A1.conj().T);H=2*np.real((A2*Wf) @ A2.conj().T)
    zb=a*np.cos(t)+1j*b*np.sin(t)
    tr=np.array([np.real(ph*f(m,zb)) for m,ph in basis])
    tf=np.fft.fft(tr,axis=1)/N
    ak=np.abs(k)
    B1=L*np.real((tf*ak) @ tf.conj().T);B32=L*np.real((tf*ak**3) @ tf.conj().T)
    def gmax(X,Y):
        w,V=np.linalg.eigh(Y);keep=w>w.max()*1e-13
        T_=V[:,keep]/np.sqrt(w[keep]);return np.linalg.eigvalsh(T_.T @ X@T_).max()
    return gmax(E,B1),gmax(H/2,B32)
for name,a,b in (("2:1",2,1),("4:1",4,1)):
    for ins in (True,False):
        print(name,"内" if ins else "外",[("M=%d"%M,)+tuple("%.6f"%x for x in run(a,b,ins,M)) for M in (12,16)],flush=True)
