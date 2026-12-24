import sys; sys.path.insert(0,'.'); import p2,numpy as np
bad=0
for r8 in (3,16):
    for N in (16,24,32,48,64):
        h=1/N; L=8*h; x,w=p2.quad(L,[np.arange(9)*h,np.arange(r8+1)*L/r8]); e=abs(w.sum()/L-1); bad+=e>1e-10
        print('x',r8,N,'%.1e'%e,end=' ')
    print()
m=0
for N in (16,24,32,48,64):
    for j in range(2*N+1):
        x,w=p2.quad(1.,[np.arange(N+1)/N+(j/2/N**2),np.array([0,.5])]); m=max(m,abs(w.sum()-1))
print('y max %.1e'%m,'bad',bad)
