from tv import *
rng=np.random.default_rng(2);N=8;w=W(N,'rough',rng);eps=1e-4
L_=[]
for sg in (1,-1):
    for i,cf in enumerate([((.5,.5),(2+sg*eps)/8),((.5,.5),(3+sg*eps)/8),((.531,.5),(2+sg*eps)/8),((.5+eps/8,.47),(2+3*sg*eps)/8)]+[(cc,np.hypot(round((cc[0]+.17)*8)/8-cc[0],round((cc[1]+.17)*8)/8-cc[1])+sg*eps/8) for cc in ((.5131,.4873),(.4711,.5307),(.44,.46))]): L_.append((sg,i,cf))
for k in range(60): L_.append(('r',k,(.4+.2*rng.random(2),.2+.1*rng.random())))
for sg,i,cf in L_:
    c=np.array(cf[0]);f,_,_=field(N,c,cf[1],w);R=[]
    for z,T in f.items():
        A=np.array([t[:3] for t in T]).mean(1);d=np.linalg.norm(np.array([t[3] for t in T])-w(A,np.tile(z,(len(A),1))),axis=1);R.append((d.max()/w.g[z]**.5,z,T,int(d.argmax())))
    r=max(R,key=lambda t:t[0])
    if r[0]>12:
        print(sg,i,'比 %.3g セル %s'%r[:2]);seen=[]
        for t in r[2]:
            q=tuple(np.round(t[2]*N-np.array(r[1]),6))
            if q not in seen: seen.append(q);print('   小片',[tuple(float(v) for v in np.round(u[0]*N-np.array(r[1]),5)) for u in r[2] if np.allclose(u[2],t[2])],'最大の所' if np.allclose(r[2][r[3]][2],t[2]) else '')
