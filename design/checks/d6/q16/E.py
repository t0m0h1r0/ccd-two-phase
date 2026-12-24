import numpy as np
def run(W,N=2048,loc=False):
    x=np.arange(N)*2*np.pi/N; s,d=np.meshgrid(x,x-np.pi,indexing='ij')
    k=np.fft.fftfreq(N,1/N); ks,kd=np.meshgrid(k,k,indexing='ij'); k2=ks**2+kd**2; k2[0,0]=1
    D=lambda f,q:np.fft.ifft2(1j*q*np.fft.fft2(f)).real
    def P(a,b):
        A,B=np.fft.fft2(a),np.fft.fft2(b); c=(ks*A+kd*B)/k2
        return np.fft.ifft2(A-ks*c).real,np.fft.ifft2(B-kd*c).real
    n=lambda a,b:np.sqrt((a*a+b*b).mean())*2*np.pi
    a0=W/4; v=np.clip((abs(d)-a0)/(W-a0),0,1); chi=1-v**4*(35-84*v+70*v**2-20*v**3)
    H=np.sin(s)*chi*(W if loc else 1)
    # u = curl psi, psi = cos-type : u_s=sin(s)cos(d), u_d=-cos(s)sin(d)
    us,ud=np.sin(s)*np.cos(d),-np.cos(s)*np.sin(d)
    Xs,Xd=D(H,kd),-D(H,ks)
    a=Xs*D(us,ks)+Xd*D(us,kd); b=Xs*D(ud,ks)+Xd*D(ud,kd)
    p=P(a,b)
    q=P(us,ud); g=P(D(H,ks),D(H,kd))
    return n(*p),n(*p)/n(a,b),n(q[0]-us,q[1]-ud),n(*g)
for loc in(False,True):
    old=None
    for W in(.8,.4,.2,.1):
        r=run(W,loc=loc); print(loc,W,*['%.3e'%z for z in r],'' if old is None else 'slope %.3f'%np.log2(old/r[0])); old=r[0]
