from c8 import *
rng=np.random.default_rng(7);tv.CAP=True
for N in (8,24,48,96):
    best=(0,)
    for t in range(150 if N<40 else 40):
        c=.42+.16*rng.random(2);R=.25;w=W0=None
        class R_:                                   # 乱数の Q2（速く作る。勾配の量はセルの行列 G から）
            pass
        M=2*N+1;w=R_();w.c=rng.standard_normal((2,M,M));w.N=N;w.__class__=type('W2',(),{'__call__':W.__call__})
        f,bad,cut=field(N,c,R,w)
        for z in cut:
            T=f[z];A=np.array([u[:3] for u in T]).mean(1);k=w.c[:,2*z[0]:2*z[0]+3,2*z[1]:2*z[1]+3].reshape(-1);g=np.sqrt(k@G@k)
            r=np.max(np.linalg.norm(np.array([u[3] for u in T])-w(A,np.tile(z,(len(A),1))),axis=1))/g
            if r>best[0]: best=(r,c,z,T)
    r,c,z,T=best;s=sup(N,c,.25,z);print('N',N,'乱数の最大 %.2f、そのセルの上限 %.2f'%(r,s),flush=True);seen=[]
    d=np.array([np.linalg.norm(u[3]) for u in T])
    for u in T:
        q=tuple(np.round(u[2]*N-np.array(z),6))
        if q not in seen: seen.append(q);print('   小片',[tuple(float(v) for v in np.round(t_[0]*N-np.array(z),4)) for t_ in T if np.allclose(t_[2],u[2])])
