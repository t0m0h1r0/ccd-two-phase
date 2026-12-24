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
    M0=reg(ycross(0,0)); Gram=sl.block_diag(M0/2,GA/2*KC+1e-3*MC)
    if want=='tool': return dict(W=np.abs(W(2)-KC).max()/np.abs(KC).max(),S=S,Avg=Avg,Gram=Gram,Am=Am,C=C,xq=xq,xw=xw,Mc=Mc,k=k,F=F,nst=nst,tau=tau,nv=nv,nc=nc,r8=r8)
    Lr=np.zeros((nc,nv+nc),complex)
    for n in range(nst-1,-1,-1): Lr=Lr@S[n%per]+tau*Avg[n%per]
    c=sl.cholesky((W(3)+W(3).conj().T)/2+1e-12*np.eye(nc)*np.abs(W(3)).max()) # c^H c=W
    g0=sl.cholesky(Gram) # upper
    def nm(Lm,g): return np.linalg.svd(GA*sl.solve_triangular(g,(c@Lm).conj().T,trans='C'),compute_uv=False)[0]
    assert abs(xw.sum()/L8-1)<1e-12
    return nm(Lr,g0), nm(T*np.eye(nc),sl.cholesky(Gram[nv:,nv:]))
def tools():
    for N in (16,24):
        for V,rl in ((0,.1),(1,.1)):
            d=run(N,2*np.pi*2*8/N,3,V,rl,want='tool'); print('W check',N,V,'%.1e'%d['W'])
        d=run(N,2*np.pi*2*8/N,3,0,.1,want='tool'); rng=np.random.default_rng(1); z=rng.normal(size=d['nv']+d['nc'])+0j; z[:d['nv']]-=z[:d['nv']].mean()
        nv=d['nv']; En=lambda z:(z.conj()@d['Gram']@z).real-1e-3*(z[nv:].conj()@np.kron(np.eye(2),d['Mc'])@z[nv:]).real
        z1=d['S'][0]@z; ym=(z[:nv]+z1[:nv])/2; e=En(z1)-En(z)+d['tau']*(ym.conj()@d['Am']@ym).real; print('energy identity',N,'%.1e'%(abs(e)/En(z)))
    for N in (16,24,32):
        kk=4*np.pi; d=run(N,kk*8/N,3,0,1.,T=2.,want='tool')
        a=np.linalg.solve(d['Mc'],(d['C'][0].conj().T*d['xw'])@np.exp(1j*kk*d['xq'])); z=np.zeros(d['nv']+d['nc'],complex); z[d['nv']:d['nv']+3]=a
        tot=0
        for n in range(d['nst']): tot=tot+d['tau']*d['Avg'][0]@z; z=d['S'][0]@z
        m=(a.conj()@d['Mc']@tot[:3]).real/(a.conj()@d['Mc']@a).real; print('int nu dt / (4 mu/(gamma k))',N,'%.5f'%(m*GA*kk/4/MU),'left %.1e'%abs(z[d['nv']:]).max())
if __name__=='__main__':
    if sys.argv[1]=='tools': tools(); sys.exit()
    for V in (int(sys.argv[2]),):
        for rl in (float(sys.argv[3]),):
            for r8,nm in ((3,'r=2.667'),(16,'r=0.5 CONTROL')):
                out=[]
                for N in (16,24,32,48,64):
                    if N==64 and V==1 and r8==16: continue
                    q=N//8; vals=[run(N,2*np.pi*j/q,r8,V,rl) for j in range(q//2+1)]
                    J=max(v[0] for v in vals); Jt=vals[-1][0]; Fz=max(v[1] for v in vals); out.append((N,J,Jt,Fz))
                s=lambda i:[round(float(np.log(b[i]/a[i])/np.log(b[0]/a[0])),2) for a,b in zip(out,out[1:])]
                print(f'V={V} rho_L={rl} {nm} J',[round(float(o[1]),4) for o in out],'slope',s(1),'| top block',[round(float(o[2]),4) for o in out],'| frozen',[round(float(o[3]),3) for o in out],'slope',s(3),flush=True)
