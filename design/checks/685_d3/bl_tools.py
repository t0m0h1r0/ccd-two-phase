from bl import *
import time
for a,b in((1,2),(1,3),(2,3),(1,5),(3,4),(5,9)):
    o,inn,rows,F=model(a,b,2.4,.13,16,info=True); I=np.array(inn,float); G_=np.array([v for v,_ in rows]); P=np.stack([(I[:,0]/40)**p*(I[:,1]/40)**q for p in range(6) for q in range(6) if p+q<=5],1)
    k=np.linalg.matrix_rank(G_,tol=1e-8); L=2*(2.4*12+0); nc=len([0 for i in range(-60,61) if abs(i*np.hypot(a,b))<2.4*12+10])
    print((a,b),'式の階数',k,'範囲の角',nc,'1角あたり %.2f'%(k/nc),'多項式の残り %.1e'%(abs(G_@P).max()/abs(G_).max()))
for r in(2.357,2.393,2.404): print('45°',r,'%.4f'%min(model(1,1,r,o/8,24)[0] for o in range(8)))
print('求積',max(abs(model(2,3,2.5,.2,16,ng=6)[i]-model(2,3,2.5,.2,16,ng=10)[i]) for i in(0,1)))
t=time.time(); print(model(1,2,2.346,0.,16)); print('秒',time.time()-t,'MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024)
