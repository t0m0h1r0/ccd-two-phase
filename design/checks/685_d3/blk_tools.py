from blk import *
import time
v=[]
for o in range(8):
    L=trace(1,2,2.346,o/8,16); p,q,t=L['F']; v.append(np.linalg.svd(ap(np.vstack([p,t]),L['V']),compute_uv=False)[-1])
print('① 0.328 か: %.4f'%min(v))
print('② 0.50〜0.53 か:',['%.3f'%min(beta(*pair(a,b,r,o/8,24),.5,noV=True,noq=True) for o in(0,2,5)) for a,b in((1,2),(3,4)) for r in(2.36,2.40)],'45°','%.3f'%beta(*pair(1,1,2.38,.1,24,kind='45',k=0),.5,noV=True,noq=True))
print('③',['%.4f'%trace(1,1,2.4,.1,16,kind='45',k=k)['g'] for k in(1,2,3,10)])
print('④ 良い組の式の数',[len(trace(b,a,2.4,.13,16)['rows']) for a,b in((1,2),(2,3),(1,5),(3,4),(5,9))],'悪い組',[len(trace(a,b,2.4,.13,16)['rows']) for a,b in((1,2),(2,3))])
for kd,a,b in(('45',1,1),('par',0,1)):
    T=trace(a,b,2.4,.1,16,kind=kd,k=3); I=np.array(T['inner'],float)/40; G_=np.array([v for v,_ in T['rows']]); P=np.stack([I[:,0]**p*I[:,1]**q for p in range(6) for q in range(6-p)],1); print('⑤',kd,len(T['rows']),'%.1e'%(abs(G_@P).max()/abs(G_).max()))
A=[beta(*pair(2,3,2.5,.2,16,ng=n),.5) for n in(6,10)]; print('⑥ %.1e'%abs(A[0]-A[1]))
P=pair(1,1,2.4,.3,16,kind='45',k=2); print('⑦',beta(*P,1/1001)-beta(*P,1000/1001))
t=time.time(); P=pair(8,9,3.066,0.,16); beta(*P,.5); print('秒 %.1f'%(time.time()-t)); t=time.time(); P=pair(1,2,3.066,0.,36); beta(*P,.5); print('秒 %.1f'%(time.time()-t),'MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024)
