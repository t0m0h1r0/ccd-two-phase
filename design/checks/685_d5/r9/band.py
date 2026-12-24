import re,numpy as np
src=open('fh.py').read().split('def kex')[0].replace("return H,fn,Pk,be*r,kt,chk,x","return H,tau,fn,be,Xp,n,ds,B0@cP,B0@c0,r")
exec(src)
a,b=1.,1.3;th=2*np.pi*np.arange(4096)/4096;p=np.c_[a*np.cos(th),b*np.sin(th)];mm=np.arange(-200,201)
o=[]
for N in(24,48,96,192):
    H,tau,fn,be,Xp,n,ds,xP,x0,r=run(N,False,False)
    q=p+tau/2*flow(p);F=np.fft.fft(q[:,0]+1j*q[:,1])/4096;Fc=F[mm]
    c=lambda z:z[:,0]+1j*z[:,1]
    ev=lambda t:(lambda E:(E@Fc,E@(1j*mm*Fc),E@(-(mm**2)*Fc)))(np.exp(1j*np.outer(t,mm)))
    def geo(t):
        Z,Z1,Z2=ev(t);return Z,-1j*Z1/abs(Z1),np.imag(np.conj(Z1)*Z2)/abs(Z1)**3
    z=c(xP);nP=c(n);t=np.angle(x0[:,0]/a+1j*x0[:,1]/b)     # 同じ σ の像の点
    ts=t.copy()
    for _ in range(8):                                    # c_P の法線の上の足
        Z,Z1,_2=ev(t);d=Z-z;tP=1j*nP
        t=t-np.real(d*np.conj(tP))/np.real(Z1*np.conj(tP))
    Z,nn,kk=geo(t);eps=np.real((Z-z)*np.conj(nP))
    f=fn*nP+be*c(Xp)
    # ds/ds′：足の写しは ds′/ds=(1+κε)/cos。κ は fn、cos=nn·nP
    rat=np.real(nn*np.conj(nP))/(1+fn*eps)
    g1=abs(f*rat-kk*nn).max()
    Zs,ns,ks=geo(ts);
    # 同じ σ：ds′/dσ は像の弧長の微分
    X1=(B(N,1)@solve(np.array([[nd((i-j+N//2)%N-N//2)[0] if abs((i-j+N//2)%N-N//2)<3 else 0 for j in range(N)] for i in range(N)]),ell(N)[0]))
    x,y=x0.T;Ju=np.c_[1.3*np.cos(1.3*y+.3)*X1[:,1]+.5*X1[:,0],-1.1*np.sin(1.1*x)*X1[:,0]-.5*X1[:,1]]
    rp=norm(X1+tau/2*Ju,axis=1);g2=abs(f*r/rp-ks*ns).max()
    e=abs(eps).max();o.append((H,e,g1,g2,abs(ds@f),min(1,e/H**4)))
o=np.array(o);s=np.log2(o[:-1]/o[1:])/np.log2(o[:-1,:1]/o[1:,:1])
for j,l in enumerate(("eps","g* foot","g* same sigma","sum f","ratio l=h^4"),1):print(l,["%.2e"%q for q in o[:,j]],np.round(s[:,j],2))
