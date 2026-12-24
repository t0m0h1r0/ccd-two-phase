from tv import *
rng=np.random.default_rng(1);w=W(12,'smooth',rng);tau=1/288;c=np.array([.4131,.4387]);best=[]
for s in range(29):
    c=c+V*tau;f,_,_=field(12,c,.25,w);h,X,P,arcs,_=mesh(12,*c,.25);cell=[tuple(np.floor(X[q].mean(0)*12+1e-9).astype(int)) for q in P]
    for z,T in f.items():
        A=np.array([t[:3] for t in T]).mean(1);r=np.max(np.linalg.norm(np.array([t[3] for t in T])-w(A,np.tile(z,(len(A),1))),axis=1))/w.g[z]**.5
        best.append((r,s,z,[[round(float(np.linalg.norm(X[a]-X[b])*12),5)*(-1 if frozenset((a,b)) in arcs else 1) for a,b in zip(P[k],P[k][1:]+P[k][:1])] for k in range(len(P)) if cell[k]==z]))
best.sort(key=lambda t:-t[0])
for b in best[:6]: print('比 %.3g 歩 %d セル %s 小片ごとの辺の長さ/h（負＝弧）'%b[:3],b[3])
