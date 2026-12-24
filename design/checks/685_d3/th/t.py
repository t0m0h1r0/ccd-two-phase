import numpy as np
R=.25; g12,w12=np.polynomial.legendre.leggauss(12); g12=(g12+1)/2; w12=w12/2
g40,w40=np.polynomial.legendre.leggauss(20); sub=16
ge=np.concatenate([(i+(g40+1)/2)/sub for i in range(sub)]); we=np.tile(w40/2/sub,sub)
def mk(W,k):
    def psi(x,y):
        r=np.hypot(x,y); q=(r-R)/W; c=np.where(abs(q)<1,(1-np.minimum(q*q,1))**3,0); return R/k*np.sin(k*np.arctan2(y,x))*c
    def dl(x,y):
        r=np.hypot(x,y); q=(r-R)/W; b=1-np.minimum(q*q,1); th=np.arctan2(y,x)
        pr=R/k*np.sin(k*th)*(-6*q*b**2/W); pt=R*np.cos(k*th)*b**3/r   # d_r psi, (1/r)d_th psi
        px=pr*x/r-pt*y/r; py=pr*y/r+pt*x/r; return py,-px
    return psi,dl
def run(N,W,psi,dl,off):
    h=1/N; i=np.arange(-N//2,N//2); X,Y=np.meshgrid((i+off[0])*h,(i+off[1])*h,indexing='ij'); X=X.ravel();Y=Y.ravel()
    m=abs(np.hypot(X+h/2,Y+h/2)-R)<W+h; X=X[m];Y=Y[m]; s=np.zeros(2); 
    A=D=0
    for a in range(0,len(X),2000):
        x=X[a:a+2000,None];y=Y[a:a+2000,None]
        gx=np.repeat(g12,12)*h; gy=np.tile(g12,12)*h; ww=np.repeat(w12,12)*np.tile(w12,12)
        u,v=dl(x+gx,y+gy); Iu=(psi(x+ge*h,y+h)-psi(x+ge*h,y))@we/h; Iv=-(psi(x+h,y+ge*h)-psi(x,y+ge*h))@we/h
        A+=h*h*(((u@ww)-Iu)**2+((v@ww)-Iv)**2).sum(); D+=h*h*((u*u+v*v)@ww).sum()
    return A,D
p=lambda x,y:x**3*y**3+x**2*y; d=lambda x,y:(3*x**3*y**2+x**2,-(3*x**2*y**3+2*x*y))
print('tool',np.sqrt(run(32,.08,p,d,(.31,.17))[0]))
for nm in 'abcd':
    Al=[];Dl=[]
    for N in (32,64,128,256):
        W=.08 if nm in 'ad' else 2/N; k=3 if nm in 'ab' else round(2*np.pi*R*N/3)
        z=np.mean([run(N,W,*mk(W,k),o) for o in ((.31,.17),(.62,.05),(.1,.83))],0); Al.append(z[0]**.5);Dl.append(z[1]**.5)
    s=lambda v:' '.join('%.2f'%np.log2(v[i+1]/v[i]) for i in range(3))
    print(nm,'A',' '.join('%.2e'%q for q in Al),'|',s(Al),'| D',' '.join('%.2e'%q for q in Dl),'|',s(Dl))
