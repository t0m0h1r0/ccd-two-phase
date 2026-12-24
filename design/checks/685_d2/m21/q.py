import sys; sys.dont_write_bytecode=True; sys.path.insert(0,"../m18")
import numpy as np, scipy.linalg as sl; from inv import C,rows
sx=np.array([[0,1],[1,0.]]); sz=np.diag([1.,-1])
def M(t,e,off): return sl.expm(e*((off+np.cos(t))*sx+np.sin(t)*sz))
def Md(t,e,off,h=1e-3): return (8*(M(t+h,e,off)-M(t-h,e,off))-(M(t+2*h,e,off)-M(t-2*h,e,off)))/(12*h)
def lin(A,z): return A[0,0]*z.real+A[0,1]*z.imag+1j*(A[1,0]*z.real+A[1,1]*z.imag)
th=np.arange(512)*2*np.pi/512; fk=np.fft.fftfreq(512,1/512)
def curve(q,A,s0):
    z1=np.abs(lin(A,1j*np.exp(1j*th))); c=np.fft.fft(z1)/512; L=c[0].real*2*np.pi; k=fk!=0; b=np.zeros(512,complex); b[k]=c[k]/(1j*fk[k])
    s=lambda x:(c[0].real*x+(np.exp(1j*np.outer(x,fk)) @ b).real-b.sum().real); u=s0+np.arange(q.n)*L/q.n; x=u/L*2*np.pi
    for _ in range(50):
        d=(s(x)-u)/np.abs(lin(A,1j*np.exp(1j*x))); x=x-d
        if abs(d).max()<1e-14: break
    X=lin(A,np.exp(1j*x)); return np.linalg.solve(q.nod,X),L
def area(q,c): return .5*(np.conj(c @ q.P)*(c @ q.P1)*q.W).sum().imag
def run(n,e,off,ns,lam,per=1):
    q=C(n); q.nod=q.B(np.arange(n)*1.).T; Gm=(q.M*q.W) @ q.M.T
    def Q(c): p=np.linalg.solve(Gm,(q.M*q.W) @ np.abs(c @ q.P1)**2); return p-p.mean()
    def K(c,v):
        R1,R2,R3,_=rows(q,c); X1=c @ q.P1; Nn=-1j*X1; s=np.linalg.lstsq(np.vstack([R1,R2,R3]),np.r_[(q.P*q.W*(np.conj(Nn)*v).real).sum(1),(q.W*(np.conj(X1)*v).real).sum(),np.zeros(n)],rcond=1e-13)[0]; return s[:n]+1j*s[n:]
    U=lambda t,z: lin(Md(t,e,off) @ np.linalg.inv(M(t,e,off)),z)
    tau=2*np.pi/ns; s0=0.; S=np.zeros(n); lm=0; H2=None; big=0
    for i in range(ns*per):
        t=i*tau; c0,L=curve(q,M(t,e,off),s0); H2=(L/n)**2
        k0=K(c0,U(t,c0 @ q.P)); f0=Q(k0)/H2
        if i==0: fst=f0
        cP=c0+tau/2*k0; c1=c0+tau*K(cP,U(t+tau/2,cP @ q.P))
        if lam:
            X1=c1 @ q.P1; d=np.linalg.solve(q.G,(q.P*q.W) @ (-1j*X1/np.abs(X1))); a0=area(q,c0); a,b,cc=area(q,d),0,area(q,c1)-a0; b=area(q,c1+d)-area(q,c1)-a
            l=-cc/b
            for _ in range(6): l=l-(a*l*l+b*l+cc)/(2*a*l+b)
            c1=c1+l*d; lm=max(lm,abs(l))
        dq=(Q(c1)-Q(c0))/H2; S+=dq; big=max(big,np.abs(dq).max())
        z,Ln=curve(q,M(t+tau,e,off),s0); X1=z @ q.P1; off_=(np.conj(X1/np.abs(X1))*((c1-z) @ q.P)).real
        s0+=(off_*q.W).sum()/n
        for _ in range(3):
            z,Ln=curve(q,M(t+tau,e,off),s0); X1=z @ q.P1; s0+=((np.conj(X1/np.abs(X1))*((c1-z) @ q.P)).real*q.W).sum()/n
    c0,L=curve(q,M(0,e,off),s0); fe=Q(K(c0,U(0,c0 @ q.P)))/H2; return S,S-tau**2/4*(fe-fst),lm,s0/Ln

if __name__=="__main__":
    rm=lambda v:np.sqrt((v**2).mean())
    print("n eps off periods | R0 (ns=40,80,160) slopes | Rlam slopes",flush=True)
    for n,e,off,per,nss in ((24,.3,.5,1,(40,80,160)),(24,.3,.5,2,(40,80)),(24,.15,.5,1,(40,80,160)),(48,.3,.5,1,(40,80,160)),(24,.3,0.,1,(40,80,160))):
        a=[];b=[]
        for ns in nss:
            x=run(n,e,off,ns,0,per); y=run(n,e,off,ns,1,per); a.append(rm(x[1])); b.append(rm(y[0]-x[0]))
        a,b=np.array(a),np.array(b); print(n,e,off,per,"|",*["%.3e"%v for v in a],np.round(np.log2(a[:-1]/a[1:]),2),"|",*["%.3e"%v for v in b],np.round(np.log2(b[:-1]/b[1:]),2),flush=True)
