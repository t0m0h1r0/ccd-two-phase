import mpmath as mp, time
mp.mp.dps=90
S=mp.mpf(1)/90
# nodal jets phi~: f 48,20,1 /90 ; f',f'' from symbols of CCD (exact rationals)
f={0:48*S,1:20*S,2:S}; k=mp.mpf(32)/45
# f' symbol i s(9/8+9c/32) -> coeffs of e^{ij th}: i s=(e-e^-)/2 ; i s c=(e2-e^-2)/4
d1={1:k*mp.mpf(9)/16,2:k*mp.mpf(9)/128}   # odd: coefficient at +j ; value at node j = coeff convention fixed by check below
# f'': 6(c-1)(1+7c/8)+135/32 s^2 = -6+(3/4)c+(21/4)c^2+135/32(1-c^2)
a0=mp.mpf(-6)+mp.mpf(135)/32; a1=mp.mpf(3)/4; a2=mp.mpf(21)/4-mp.mpf(135)/32
d2={0:k*(a0+a2/2),1:k*a1/2,2:k*a2/4}
def jet(q,j):
    s=abs(j)
    if q==0: return f.get(s,mp.mpf(0))
    if q==1: return -d1.get(s,mp.mpf(0))*mp.sign(j)
    return d2.get(s,mp.mpf(0))
B=[[1,0,0,-10,15,-6],[0,1,0,-6,8,-3],[0,0,.5,-1.5,1.5,-.5],[0,0,0,10,-15,6],[0,0,0,-4,7,-3],[0,0,0,.5,-1,.5]]
PC={i:[sum(v*mp.mpf(B[r][c]) for r,v in enumerate([jet(0,i),jet(1,i),jet(2,i),jet(0,i+1),jet(1,i+1),jet(2,i+1)])) for c in range(6)] for i in range(-3,3)}
def phi(x):
    i=int(mp.floor(x)); 
    if i not in PC: return mp.mpf(0)
    t=x-i; r=mp.mpf(0)
    for c in reversed(PC[i]): r=r*t+c
    return r
from mpmath.calculus.quadrature import GaussLegendre
def gl(n):
    import numpy as np
    xs=[];ws=[]
    for x0 in np.polynomial.legendre.leggauss(n)[0]:
        x=mp.mpf(float(x0))
        def pd(x):
            p0,p1=mp.mpf(1),x
            for k in range(2,n+1): p0,p1=p1,((2*k-1)*x*p1-(k-1)*p0)/k
            return p1,n*(x*p1-p0)/(x*x-1)
        for _ in range(8):
            p,q=pd(x); x-=p/q
        q=pd(x)[1]; xs.append((1+x)/2); ws.append(1/((1-x*x)*q*q))
    T5=max(abs(mp.fsum(w*x**k for x,w in zip(xs,ws))-mp.mpf(1)/(k+1)) for k in range(2*n)); assert T5<mp.mpf(10)**-60,T5
    print('T5',mp.nstr(T5,3)); return xs,ws
G,W=gl(12)
def tab(d): # phi values needed: phi(x+d-m)
    return [{m:phi(x+d-m) for m in range(-10,12)} for x in G]
def Fm(T,t):
    e={m:mp.expj(-t*m) for m in range(-10,12)}; M=mp.matrix(6,12)
    for q in range(12):
        for j in range(6): M[j,q]=mp.fsum(e[m]*T[q][m]*T[q].get(m+j,mp.mpf(0)) for m in range(-5,7))
    return M
T0=tab(mp.mpf(0))
def Lfac(t):
    C0=Fm(T0,t); D=mp.diag(W); Gm=C0*D*C0.H; L=mp.cholesky(Gm); Li=L**-1; return Li*C0,Li
def A(d,t,Td):
    Q,Li=Lfac(t); return (Li*Fm(Td,t))*mp.diag(W)*Q.H
if __name__=='__main__':
    t0=time.time()
    r=max(abs(mp.fsum(phi(x-m)*mp.mpf(m)**p for m in range(-8,9))-mp.fsum(phi(x-m+3)*mp.mpf(m-3)**p for m in range(-5,12))) for x in G for p in range(6))
    lin=max(abs(mp.fsum(phi(x-m)*mp.mpf(m) for m in range(-8,9))-x) for x in G); print('T1 lin %s  PU %s'%(mp.nstr(lin,3),mp.nstr(max(abs(mp.fsum(phi(x-m) for m in range(-8,9))-1) for x in G),3)))
    th=[mp.mpf(1)/100,mp.mpf(1)/10]+[mp.pi*i/8 for i in range(1,9)]
    print('T2',mp.nstr(max(abs(z) for z in (A(0,th[3],T0)-mp.eye(6))),3)); T1=tab(mp.mpf(1)); print('T4',[mp.nstr(abs(z),8) for z in mp.eig(A(1,th[3],T1),left=False,right=False)])
    for ds in ('0.5','0.2','0.1','0.05','0.02','0.005'):
        d=mp.mpf(ds); Td=tab(d); out=[]
        for t in th:
            M=A(d,t,Td); rho=max(abs(z) for z in mp.eig(M,left=False,right=False)); P=M**int(round(10/float(d)))
            out.append((float(t),float(rho**(1/d)),mp.nstr(mp.svd_c(M,compute_uv=False)[0],6),mp.nstr(mp.svd_c(P,compute_uv=False)[0],3)))
        b=max(out,key=lambda z:z[1]); print('d',ds,'growth/cell: max %.6g at th %.3f, th=.01: %.6g, th=pi: %.6g | 1-step norm %s | 10-cell norm max %s'%(b[1],b[0],out[0][1],out[-1][1],b[2],max((o[3] for o in out),key=lambda s:mp.mpf(s))),'%.0fs'%(time.time()-t0),flush=True)
