import numpy as np
def overlap(m,a,b):  # 区間 [b_j] と D 動いた区間 [a_i] の重なり（周期 1）
    n=len(m); T=np.zeros((n,n))
    for s in (-1,0,1):
        lo=np.maximum(a[:-1,None]+s,b[None,:-1]); hi=np.minimum(a[1:,None]+s,b[None,1:]); T+=np.maximum(hi-lo,0)
    return T
def go(N,kind,p=1):
    h=1/N; D=h*h
    if kind=='gauss': g,w=np.polynomial.legendre.leggauss(8); x=((np.arange(N)[:,None]+(g+1)/2)*h).ravel(); m=np.tile(w/2*h,N)
    else: n=4*N; x=(np.arange(n)+.5)/n; m=np.full(n,1/n)
    n=len(x)
    if kind in('gauss','B1'):
        e=np.concatenate([[0],np.cumsum(m)]); T=overlap(m,e+D,e); R=(T/T.sum(0)).T
    else:
        R=np.zeros((n,n)); l=1/n; t=-D/l  # 新しい点から見た位置：旧い点は j*l + D
        S=np.arange(-(p+1)//2,(p+1)//2)  # 新しい点を挟む p+1 点
        for k in S: R[np.arange(n),(np.arange(n)+k)%n]=np.prod([(t-q)/(k-q) for q in S if q!=k])
    u=np.sin(2*np.pi*x); v=R@u; idn=0
    if kind in('gauss','B1'): idn=abs(m@u**2-m@v**2-np.sum(T*(u[:,None]-v[None,:])**2))
    E0=m@u**2/2; P=np.linalg.matrix_power(R,N*N)@u
    ex=np.sin(2*np.pi*(x-1)); amp=2*(m@(P*ex))
    return np.sqrt(m@(P-ex)**2),E0-m@P**2/2,amp,idn,abs(m@P-m@u),abs(R.sum(1)-1).max()
Ns=(16,32,64,128)
for kind,p in (('B1',1),('gauss',1),('C',1),('C',3),('C',5)):
    r=np.array([go(N,kind,p) for N in Ns]); sl=lambda c:np.round(np.log2(np.abs(r[:-1,c]/r[1:,c])),3)
    print(kind,p,'err',r[:,0],'slope',sl(0),'\n   Eloss',r[:,1],'slope',sl(1),'ident',r[:,3].max(),'dP',r[:,4].max(),'R1-1',r[:,5].max())
    if kind=='B1': print('   amp/pred',r[:,2]/np.exp([-(1/(4*N)-1/N**2)/2*(2*np.pi)**2 for N in Ns]))
