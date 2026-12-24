import numpy as np
x,w=np.polynomial.legendre.leggauss(200)
for L in(12,16):
    z=(x+1)*L/2;q=np.sqrt(w*L/2);K=np.exp(-(z[:,None]+z)**2/4)/np.sqrt(4*np.pi)*q*q[:,None];print('h*',np.linalg.norm(K,2),np.linalg.norm(K))
y=np.linspace(.5,3,100001);print('max',((1-np.exp(-y))/np.sqrt(y)).max())
# 時間発展を直に回す：波ごと、交互の源
for N,h in((16,1/8),(64,1/16),(256,1/32)):
    o=[]
    for r in(1e2,1e4,1e6,1e8):
        lam=(np.pi*np.arange(1,400))**2;t=h*h;u=0*lam;m=0
        for n in range(N):
            zz=r*t*lam;u=((2-zz)*u+2*zz*(-1)**n/np.sqrt(lam))/(2+zz);m=max(m,abs(u).max())
        o.append(round(float(m),3))
    print(N,o)
