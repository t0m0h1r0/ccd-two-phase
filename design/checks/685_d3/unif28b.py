import re,numpy as np
src=open('unif28.py').read().split("for C0 in (1,100):")[0]; exec(src)
for C0 in (1,100):
    for N in (24,48,96,192):
        h=1/N; o=[]
        for a in (1,3,10):
            sp=a*np.sqrt(C0)*h*h; w=0
            for D in ((1,0),(1,1),(1,2),(2,3)):
                e=np.array(D)/np.hypot(*D); n=np.array([-e[1],e[0]])
                C=[rng.uniform(0,h,2) for _ in range(20)]+[-R*n+s*n*h**4*C0*.99-e*sp*f for s in (-1,0,1) for f in (0,.5)]+[np.zeros(2),-e*sp/2]
                w=max(w,max(Q(N,sp*e,c,C0) for c in C))
            o.append('%.3f'%w)
        print(C0,N,o,flush=True)
