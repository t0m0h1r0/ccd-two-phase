# linearised 2-phase strip, equal viscosity, material frame; single S(x)S stream space (no ties, no M_C/M_T, no tables)
import sys, numpy as np, scipy.linalg as sl
from numpy.polynomial.legendre import leggauss
MU,GA,TT=.1,1.,.25; G,Wg=leggauss(8)
def B5(x,d):
    # centred quintic B-spline, d-th derivative
    from math import comb,factorial
    s=0*x
    for j in range(7): s=s+(-1)**j*comb(6,j)*np.maximum(x+3-j,0)**(5-d)*((x+3-j)>0)
    return s/factorial(5-d)
def ev(x,n,h,off,th,d):
    # n Bloch splines, period n*h, phase th per period: rows=points
    L=n*h; o=np.zeros((x.size,n),complex)
    lo=int(np.floor((x.min()-off)/L))-7//n-2; hi=int(np.ceil((x.max()-off)/L))+7//n+2
    for l in range(lo,hi+1):
        o+=np.exp(1j*th*l)*B5((x[:,None]-off-(np.arange(n)+l*n)*h)/h,d)/h**d
    return o
def quad(L,brk):
    b=np.unique(np.round(np.concatenate([[0,L]]+[np.mod(x,L) for x in brk]),13)); b=b[(b>=0)&(b<L-1e-9)]; b=np.append(b,L)
    a,c=b[:-1],b[1:]; return ((a+c)/2+(c-a)/2*G[:,None]).ravel(),((c-a)/2*Wg[:,None]).ravel()
def run(N,th,r8,V,rl,T=TT,want=''):
    # box 1x1, N cells, x-block of 8 cells, r8 curve nodes per block; phases: light strip 0<y<1/2
    h=1/N; tau=h*h; L8=8*h; nst=int(round(T/tau)); hc=L8/r8
    xq,xw=quad(L8,[np.arange(9)*h,np.arange(r8+1)*hc])
    X=[ev(xq,8,h,0,th,d) for d in range(3)]; C=[ev(xq,r8,hc,0,th,d) for d in range(2)]
    ip=lambda a,b:(a.conj().T*xw)@b
    Mx,Kx,Lx=ip(X[0],X[0]),ip(X[1],X[1]),ip(X[2],X[2]); Mc,Kc=ip(C[0],C[0]),ip(C[1],C[1]); R=ip(C[0],-X[1]) # u_y=-psi_x
    ps=[0.,.5]; g=np.arange(N+1)*h
    def ycross(o1,o2):
        yq,yw=quad(1.,[g+o1,g+o2,np.array(ps)]); A=[ev(yq,N,h,o1,0,d).real for d in range(2)]; D=[ev(yq,N,h,o2,0,d).real for d in range(2)]
        w=yw*np.where(yq<.5,rl,1.); return np.kron(Mx,(A[1].T*w)@D[1])+np.kron(Kx,(A[0].T*w)@D[0])
    def visc(o):
        yq,yw=quad(1.,[g+o]); A=[ev(yq,N,h,o,0,d).real for d in range(3)]; f=lambda i:(A[i].T*yw)@A[i]
        return MU*(np.kron(Mx,f(2))+2*np.kron(Kx,f(1))+np.kron(Lx,f(0)))
    nv=8*N; nc=2*r8
    def trace(o): return np.vstack([np.kron(R,ev(np.array([p]),N,h,o,0,0).real) for p in ps])
    MC=np.kron(np.eye(2),Mc); KC=np.kron(np.eye(2),Kc); I=np.eye(nc)
    pin=np.ones((nv,1))/np.sqrt(nv) if abs(np.sin(th/2))<1e-9 else None
    def reg(A): return A if pin is None else A+np.trace(A).real/nv*(pin@pin.T)
    per=int(round(1/(V*tau/h))) if V else 1
    S=[];Avg=[]
    for j in range(per):
        o0,om,o1=[(q*V*tau)%1. for q in (j,j+.5,j+1)]
        if V==0: M0=Mm=M1=ycross(0,0); Gm0=G1m=G10=M0
        else: Mm,M1,Gm0,G1m,G10=ycross(om,om),ycross(o1,o1),ycross(om,o0),ycross(o1,om),ycross(o1,o0)
        t=np.linalg.solve(MC,trace(om)); Am=visc(om)
        # nu_m=nu+tau/2 t y_m ; 2(y_m-y_n,v)+tau a+tau GA (nu_m', (t v)')=0
        K=reg(2*Mm+tau*Am+tau*tau/2*GA*t.conj().T@KC@t)
        ym=np.linalg.solve(K,np.hstack([2*Gm0,-tau*GA*t.conj().T@KC]))
        yn=np.linalg.solve(reg(M1),2*G1m @ ym-np.hstack([G10,np.zeros((nv,nc))]))
        nn=np.hstack([np.zeros((nc,nv)),I])+tau*t@ym
        S.append(np.vstack([yn,nn])); Avg.append((np.hstack([np.zeros((nc,nv)),I])+nn)/2)
    # weights by Fourier sum
    k=(th+2*np.pi*np.arange(-60*r8,60*r8+1))/L8; bh=hc*np.sinc(k*hc/2/np.pi)**6; E=np.exp(1j*np.outer(k,np.arange(r8))*hc) # conj sign below
    F=(bh[:,None]*E.conj())/np.sqrt(L8)
    W=lambda s:np.kron(np.eye(2),(F.conj().T*np.abs(k)**s)@F)
    assert abs(xw.sum()/L8-1)<1e-12
    c=sl.cholesky((W(3)+W(3).conj().T)/2+1e-12*np.eye(nc)*np.abs(W(3)).max())
    gc={}
    def nm(Lm,p):
        if p not in gc:
            o=(p*V*tau)%1.; gc[p]=sl.cholesky(sl.block_diag(reg(ycross(o,o))/2,GA/2*KC+1e-3*MC))
        return float(np.linalg.svd(GA*sl.solve_triangular(gc[p],(c@Lm).conj().T,trans='C'),compute_uv=False)[0])
    st=nst//64; res=[]
    for j0 in ([0] if V==0 else [q*per//4 for q in range(4)]):
        Lr=np.zeros((nc,nv+nc),complex); r=[]
        for n in range(nst-1,-1,-1):
            q=(n+j0)%per; Lr=Lr@S[q]+tau*Avg[q]
            if (nst-n)%st==0: r.append(nm(Lr,q))
        res.append(r)
    return np.array(res)
if __name__=='__main__':
    V=int(sys.argv[1]); rl=float(sys.argv[2]); T=[]
    Ns=(32,48,64)
    for N in Ns:
        q=N//8; A=np.array([run(N,2*np.pi*j/q,3,V,rl) for j in range(q//2+1)]) # block, phase, time
        T.append(A.max(0))
    def row(nm,f):
        v=[f(a) for a in T]; print(f'V={V} rho_L={rl} {nm:16s}',['%.4f'%x for x in v],'slope',['%.2f'%(np.log(v[i+1]/v[i])/np.log(Ns[i+1]/Ns[i])) for i in (0,1)],flush=True)
    row('T=1/4 phase0',lambda a:a[0,63])
    for k,nme in ((15,'T=1/16'),(31,'T=1/8'),(63,'T=1/4')): row(nme,lambda a:a[:,k].max())
    row('max 64 times',lambda a:a.max()); print('   argmax time',[round((int(a.max(0).argmax())+1)/256,3) for a in T],'phase spread at 1/4',['%.1e'%(np.ptp(a[:,63])/a[:,63].max()) for a in T])
