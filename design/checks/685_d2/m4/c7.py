import tv;from tv import *
rng=np.random.default_rng(4)
for cap in (False,True):
    tv.CAP=cap
    for k,N in ((2,6),(4,10),(6,14),(10,22)):
        ws=[W(N,'rough',rng) for _ in range(4)];m=0
        for eps in (1/(10*k),1/(30*k),1e-3,1e-5):
            for w in ws:
                c=np.array([.5+.37/N,.5]);f,bad,_=field(N,c,(k+eps)/N,w);assert bad==0
                for z,T in f.items():
                    A=np.array([t[:3] for t in T]).mean(1);m=max(m,np.max(np.linalg.norm(np.array([t[3] for t in T])-w(A,np.tile(z,(len(A),1))),axis=1))/w.g[z]**.5)
        print('帽子を一様に' if cap else '置かない','R/h',k,'C2 %.2f'%m,flush=True)
