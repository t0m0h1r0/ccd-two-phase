import sys,time,math,numpy as np
sys.argv,av=[sys.argv[0]],sys.argv[1:]
import tie_box as TB
G,Wg=np.polynomial.legendre.leggauss(10); t0=np.r_[(G+1)/4,(G+1)/4+.5]; w0=np.r_[Wg,Wg]/4
def basis(N):
    s=(np.arange(N)[:,None]+t0).ravel(); d=s[:,None]-np.arange(N); f=lambda sh,k:TB.phi((d-sh+N/2)%N-N/2,k)
    return s,f(0,0),f(0,1),f(.5,0),np.tile(w0,N)
def flow(kind):
    if kind=='tg': return lambda x,y,t:(np.sin(x)*np.cos(y),-np.cos(x)*np.sin(y)),(.3,.2)
    if kind=='C': return lambda x,y,t:(np.sin(x)*np.cos(y)+.5*np.sin(2*y+t),-np.cos(x)*np.sin(y)+.3*np.cos(x-t)),(0.,0.)
    return lambda x,y,t:(-(y-.1)+.3,(x+.2)-.1),(.3,.2)
def rk(f,z,t,h):
    k1=np.array(f(*z,t));k2=np.array(f(*(z+h/2*k1),t+h/2));k3=np.array(f(*(z+h/2*k2),t+h/2));k4=np.array(f(*(z+h*k3),t+h));return z+h/6*(k1+2*k2+2*k3+k4)
def length(z):
    M=z.shape[1];k=np.fft.rfftfreq(M,1/M);d=np.fft.irfft(1j*k*np.fft.rfft(z),M);return np.hypot(*d).mean()*2*np.pi
def circ(M,c): a=2*np.pi*np.arange(M)/M; return np.array([c[0]+np.cos(a),c[1]+np.sin(a)])
RR=[]
def tend(kind,s):
    f,c=flow(kind);z=circ(2048,c);t=0;h=.002
    while t<1-1e-9:
        z1=rk(f,z,t,h);
        if length(z1)>=2*np.pi*s: 
            a,b=0.,h
            for _ in range(50):
                m=(a+b)/2
                if length(rk(f,z,t,m))>=2*np.pi*s:b=m
                else:a=m
            return t+a
        z=z1;t+=h
    return 1.
def march(N,kind,T,row,amp=1.):
    s,P,Q,Ph,W=basis(N);H=2*np.pi/N;f,cen=flow(kind);n=int(np.ceil(T/(.5*H*H)));tau=T/n;nn=np.arange(N)
    c=np.linalg.solve(TB.phi((nn[:,None]-nn+N/2)%N-N/2,0),circ(N,cen).T).T; z=circ(2048,cen); dM=Ph-np.roll(Ph,-1,1)
    x=(s-(np.floor(.3*N)+.2)+N/2)%N-N/2; pk=np.exp(-(x/4)**2/2)*np.cos(2*np.pi*x/4); dp=np.gradient(pk,s); dp=-(x/16)*pk-np.exp(-(x/4)**2/2)*np.sin(2*np.pi*x/4)*2*np.pi/4
    nrm=math.sqrt((W*dp*dp).sum()/H); eB=pk*H**4/nrm/T*amp; eC=pk*H**3*amp
    def K(cg,cr,t,e):
        X1=cg@Q.T;g=np.hypot(*X1);tx,ty=X1/g;nx,ny=ty,-tx;u,v=f(*(cr@P.T),t);u=u+e*nx;v=v+e*ny;a=W*g
        A=np.vstack([np.hstack([(P*(a*nx)[:,None]).T@P,(P*(a*ny)[:,None]).T@P]),np.r_[(a*tx)@P,(a*ty)@P][None],np.hstack([(dM*(W*X1[0])[:,None]).T@Q,(dM*(W*X1[1])[:,None]).T@Q])[:-1]])
        b=np.r_[(P*a[:,None]).T@(u*nx+v*ny),a@(u*tx+v*ty),np.zeros(N-1)]
        return np.linalg.solve(A[:],b).reshape(2,N) if A.shape[0]==A.shape[1] else np.linalg.lstsq(A,b,rcond=1e-12)[0].reshape(2,N)
    area=lambda c:.5*(W*((c@P.T)[0]*(c@Q.T)[1]-(c@P.T)[1]*(c@Q.T)[0])).sum()
    A0=area(c);mass=(P*W[:,None]).T@P;D=[];RR.clear();idm=0
    for k in range(n):
        t=k*tau;c0d=K(c,c,t,eC if row=='C' else 0.);xt=c+tau/2*c0d
        c1=c+tau*(cd:=K(xt,xt,t+tau/2,eB if row=='B' else 0.))
        X1=xt@Q.T;g=np.hypot(*X1);nv=np.array([X1[1],-X1[0]])/g;d=np.linalg.solve(mass,(P*W[:,None]).T@nv.T).T;lam=0.
        for _ in range(6): lam-=(area(c1+lam*d)-A0)/((area(c1+(lam+1e-4)*d)-area(c1+(lam-1e-4)*d))/2e-4)
        new=c1+lam*d
        if k==n//2:
            sq=lambda a,b:((a@Q.T)*(b@Q.T)).sum(0);pr=lambda q:dM.T@(W*q)
            l=pr(sq(new,new)-sq(c,c));r_=pr(tau**2*sq(cd-c0d,cd)+tau*lam*sq(d,cd)+2*lam*sq((c+new)/2,d));idm=np.abs(l-r_).max()/H**2
        c=new;z=rk(f,z,t,tau)
        if (k+1)%max(1,n//20)==0 or k==n-1:
            g=np.hypot(*(c@Q.T));D.append(g*N/length(z)-1);RR.append((g.min()/H,g.max()/H))
    return np.array(D),idm,abs(area(c)/A0-1),length(z)/(2*np.pi),n
if __name__=='__main__':
    kind,s,Ns=av[0],float(av[1]),[int(q) for q in av[2:]]; T=.5 if kind=='rot' else tend(kind,s); pv={}
    print(kind,'T %.4f'%T,flush=True)
    for N in Ns:
        t1=time.time();A,i,ar,ss,n=march(N,kind,T,'A');rr=(2.35619*min(a for a,_ in RR),2.35619*max(b for _,b in RR));o={'A':np.abs(A).max()}
        for r in 'BC': o[r]=np.abs(march(N,kind,T,r)[0]-A).max()
        sl={r:math.log(pv[r]/o[r])/math.log(N/pv['N']) if pv else float('nan') for r in o}; pv=dict(o,N=N)
        print('N',N,'n',n,'s %.4f'%ss,' '.join('%s %.3e(%.2f)'%(r,o[r],sl[r]) for r in 'ABC'),'min %.2e'%A.min(),'r[%.4f,%.4f]'%rr,'ident %.1e area %.1e %.0fs'%(i,ar,time.time()-t1),flush=True)
