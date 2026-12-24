from z1 import *
for D in (.04,.02,.01,.005):
    mz,cl,Dl,gs,_=run(D); m1=run(D,False)[0]
    A=sum(x*g[7] for x,g in zip(mz,gs)); A1=sum(x*g[7] for x,g in zip(m1,gs)); 
    def f(Dl,A):
        lo,hi=0.,100.
        for _ in range(45):
            c=(lo+hi)/2
            if np.linalg.eigvalsh(Dl-c*A)[-1]>1e-14: lo=c
            else: hi=c
        return hi
    print(D,'eff const (th=2muz) %.3f'%f(Dl,A),' (th=2mu, /mu) %.3f'%f(run(D,True,2*m1)[2],A1))
