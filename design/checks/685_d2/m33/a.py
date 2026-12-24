import numpy as np
n=400;p=np.arange(n)*2*np.pi/n;k=np.fft.fftfreq(n,1/n);k[n//2]=0
d=lambda f:np.fft.ifft(1j*k[:,None]*np.fft.fft(f,axis=0),axis=0).real
cr=lambda a,b:a[:,0]*b[:,1]-a[:,1]*b[:,0]
area=lambda c:.5*cr(c,d(c)).sum()*2*np.pi/n
flux=lambda a,b:(cr(a,d(b)).sum())*2*np.pi/n
def vel(x,amp):  # 流れ関数の回転（発散 0）。amp：局所の乱れ
    X,Y=x[:,0],x[:,1];B=amp*np.exp(-(((X-1.1)**2+(Y-.3)**2)/.02));q=-2/.02
    # ψ = sin(X+.3)cos(1.3Y)+.2X²Y + B·X
    px=np.cos(X+.3)*np.cos(1.3*Y)+.4*X*Y+B*(1+X*q*(X-1.1));py=-1.3*np.sin(X+.3)*np.sin(1.3*Y)+.2*X*X+B*X*q*(Y-.3)
    return np.stack([py,-px],1)
c0=np.stack([1.2*np.cos(p),.8*np.sin(p)+.1*np.cos(2*p)],1)
for tau in (.02,.01):
    pred=c0+tau/2*vel(c0,0.)
    out={}
    for amp in (0.,.05):
        w=vel(pred,amp);c1=c0+tau*w;e=(c0+c1)/2-pred
        dA=area(c1)-area(c0);out['予測',amp]=dA
        m=c0.copy()
        for _ in range(200):m=c0+tau/2*vel(m,amp)
        dI=area(2*m-c0)-area(c0);out['陰',amp]=dI
        # w·n の回転の分 ∮ w×X_m' は発散 0 で 0
        print(tau,amp,'予測の曲線 ΔA %.6e  式 τ∮w×e′ %.6e 差 %.0e | ∮w×X_m′ %.0e | 陰（平均の曲線）ΔA %.0e'%(dA,tau*flux(w,e),dA-tau*flux(w,e),flux(w,pred),dI))
    print('  局所の乱れで動く面積：予測 %.3e  陰 %.0e'%(out['予測',.05]-out['予測',0.],out['陰',.05]-out['陰',0.]))
