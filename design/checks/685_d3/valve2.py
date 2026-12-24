import numpy as np
from valve import M,V,p
def step(o,y,q,n,nt,tk,dl,valve,beta=.25,U=0.):
    N=o.N; s=o.c+np.tile(__import__('valve').xg,N); L=lambda k:o.V.T@(o.w*np.sin(2*np.pi*(s-k*dl)/N))*np.sqrt(2)  # 荷重（時刻 k の位置）
    l=L(n); H=2*o.G+nt*o.A+.5*tk*tk*np.outer(l,l); ym=np.linalg.solve(H,2*o.G@y-tk*q*l); q1=q+tk*(l@ym); z=2*ym-y; f=o.Vs@z
    eps=(np.bincount(o.c,o.w*f,N)-np.bincount(o.ce,o.We*(o.Ve@z),N))*N; f=f-eps[o.c]; yp=np.linalg.solve(o.G,o.V.T@(o.w*f))
    mv=o.w@(o.V@yp); K=lambda v:.5*v@o.G@v; d=lambda v,w_:.5*(v-w_)@o.G@(v+w_); dis=nt*ym@o.A@ym; de=d(yp,y)+.5*(q1-q)*(q1+q); th=0; ok=True
    if valve and de>-(1-beta)*dis:
        need=de+(1-beta)*dis; m=o.Q.T@o.G@yp; g=lambda t:.5*np.sum(m*m*(1-1/(1+t*o.lam.clip(0))**2)); a,b=0.,1e-14
        ok=.5*np.sum(m[o.lam>1e-9]**2)>need
        if ok:
            while g(b)<need: b*=4
            for _ in range(200): c=(a+b)/2; a,b=(c,b) if g(c)<need else (a,c)
            th=b; yp=o.Q@(m/(1+th*o.lam.clip(0))); de=d(yp,y)+.5*(q1-q)*(q1+q)
    return yp,q1,de,de+(1-beta)*dis,th,ok,ym
N=16; dl=.3; o=M(N,dl); s=o.c+np.tile(__import__('valve').xg,N)
for r in (1e-2,1.):
    nt=r/N**2; tk=.05
    l=o.V.T@(o.w*np.sin(2*np.pi*s/N))*np.sqrt(2); y0=np.linalg.solve(2*o.G,tk*l)     # ym=0, q=1
    for v in (0,1): R=step(o,y0,1.,0,nt,tk,dl,v); print('W5 r',r,'valve',v,'|ym| %.0e dE/K %.2e bal/K %.2e th/nt %.2e ok %s'%(abs(R[6]).max(),R[2]/(.5*y0@o.G@y0),R[3]/(.5*y0@o.G@y0),R[4]/nt,R[5]))
    fin=[]
    for v in (0,1):
        y,q=np.zeros(N)+0,1.; up=0; ba=-9; th=0; ok=True; ns=4000 if r<.1 else 400; Emin=0
        for n in range(ns):
            E=.5*y@o.G@y+.5*q*q; y,q,de,bl,t,k,_=step(o,y,q,n,nt,tk,dl,v); up+=de>1e-15*E; ba=max(ba,bl/E); th+=t>0; ok&=k
        fin.append(np.append(y,q)); print('W6 r',r,'valve',v,'n_up',up,'max bal/E %.1e'%ba,'th>0',th,'/',ns,'ok',ok,'E end %.2e'%E)
    print('W7 diff %.1e'%(np.linalg.norm(fin[0]-fin[1])/np.linalg.norm(fin[0])))
