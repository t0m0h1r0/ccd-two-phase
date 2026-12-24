import numpy as np
from scipy.interpolate import BSpline
p=3; xg,wg=np.polynomial.legendre.leggauss(p+1); xg=(xg+1)/2; wg=wg/2; x2,w2=np.polynomial.legendre.leggauss(8); x2=(x2+1)/2; w2=w2/2
b=BSpline.basis_element(np.arange(p+2),extrapolate=False); db=b.derivative()
def V(N,s,f=b):   # 点 s（セル単位）
    A=np.zeros((len(s),N))
    for j in range(N): r=np.mod(s-j,N); A[:,j]=np.nan_to_num(f(r))
    return A
class M:
    def __init__(o,N,dl):
        o.N=N; h=1/N; o.c=np.repeat(np.arange(N),p+1); s=o.c+np.tile(xg,N); o.w=np.tile(wg,N)*h; o.V=V(N,s); o.G=(o.V.T*o.w)@o.V; dV=V(N,s,db)*N; o.A=(dV.T*o.w)@dV
        o.Vs=V(N,s-dl)     # ずらした場（z∘Φ^-1）を新しい点で
        q=[]; W=[]; cc=[]   # セルごとの厳密な積分：折れ dl で割る
        for k in range(N):
            for a,bb in ((0,dl),(dl,1)): q+=list(k+a+(bb-a)*x2); W+=list((bb-a)*w2*h); cc+=[k]*8
        o.Ve=V(N,np.array(q)-dl); o.We=np.array(W); o.ce=np.array(cc); o.lam,o.Q=__import__('scipy.linalg',fromlist=['eigh']).eigh(o.A,o.G)
    def step(o,y,nt,valve,beta=.25):   # nt = nu*tau
        ym=np.linalg.solve(2*o.G+nt*o.A,2*o.G@y); z=2*ym-y; f=o.Vs@z; N=o.N
        eps=(np.bincount(o.c,o.w*f,N)-np.bincount(o.ce,o.We*(o.Ve@z),N))*N; f=f-eps[o.c]     # 旧い側は厳密
        yp=np.linalg.solve(o.G,o.V.T@(o.w*f)); E=lambda v:.5*v@o.G@v; dis=nt*ym@o.A@ym; tar=E(y)-(1-beta)*dis; th=0.; ok=True
        if valve and E(yp)>tar:
            m=o.Q.T@o.G@yp; e=lambda t:.5*np.sum((m/(1+t*o.lam))**2); lim=.5*np.sum(m[o.lam<1e-9]**2)
            if lim>tar: ok=False
            else:
                a,b_=0.,1e-12
                while e(b_)>tar: b_*=4
                for _ in range(200):
                    c=(a+b_)/2; a,b_=(c,b_) if e(c)>tar else (a,c)
                th=b_; yp=o.Q@(m/(1+th*o.lam))
        return yp,E(yp)-tar,E(yp)-E(y),th,ok
def run(o,y,nt,nst,valve):
    E0=.5*y@o.G@y; mom=lambda v:np.sum(o.w*(o.V@v)); m0=mom(y); up=-9; bal=-9; ths=[]; ok=True; nup=0
    for _ in range(nst):
        En=.5*y@o.G@y; y,ba,dE,th,k=o.step(y,nt,valve); up=max(up,dE/En); nup+=dE>1e-14*En; bal=max(bal,ba/En); ths.append(th); ok&=k
    return y,up,nup,bal,np.array(ths),ok,abs(mom(y)-m0)/np.sqrt(2*E0)
if __name__=='__main__':
    N=32; o=M(N,.3); nt=300/N**2
    for sd in range(5):
        y=np.random.default_rng(sd).normal(size=N); y-=y.mean()
        r=run(o,y,nt,400,False); q=run(o,y,nt,400,True); u=run(o,y+5,nt,400,True)
        print('W1 up %.2e n %d | W2 bal %.1e nup %d ok %s mom %.1e th>0 %d maxth/nt %.2e | W4 th %.1e y %.1e'%(r[1],r[2],q[3],q[2],q[5],q[6],(q[4]>0).sum(),q[4].max()/nt,abs(u[4]-q[4]).max()/max(q[4].max(),1e-300),np.linalg.norm(u[0]-5-q[0])/np.linalg.norm(y)))
    for N in (16,32,64):
        o=M(N,.3); s=np.sin(2*np.pi*np.arange(N)/N); r=run(o,s,1/N**2,N*N//10,True); print('W3',N,'th>0',(r[4]>0).sum(),'steps',len(r[4]),'bal %.1e'%r[3])
