from tv import *
import sys
for seed in (1,2,3):
    pv=None
    for N in (8,12,16,24):
        rng=np.random.default_rng(seed);h=1/N;tau=h*h/2;n=int(round(.1/tau));w=W(N,'rough',rng);K=16
        g=(np.arange(K*N)+.5)/(K*N);Q=np.stack(np.meshgrid(g,g,indexing='ij'),-1).reshape(-1,2);cl=(Q*N).astype(int);inn=np.all((Q+V*tau<1),1);Q=Q[inn];cl=cl[inn]
        c=np.array([.4131,.4387]);f0,fx,cut=field(N,c,.25,w);q=np.zeros((N,N));tot=0;nc=np.zeros((N,N));bad=fx
        for s in range(n):
            c=c+V*tau;f1,fx,cut1=field(N,c,.25,w);bad+=fx
            d=np.sum((ev(f1,N,Q+V*tau)-ev(f0,N,Q))**2,axis=1);S=np.zeros((N,N));np.add.at(S,(cl[:,0],cl[:,1]),d/(K*N)**2)
            m=np.zeros((N,N))
            for z in cut|cut1: m[z]=1
            S*=m;q+=S;nc+=m;tot+=np.sqrt(S.sum());f0,cut=f1,cut1
        r=(tot/w.G,np.max(q/(h*h*w.g)));print('種',seed,'N',N,'歩',n,'(ii) %.3f (i) 最大 %.2f 平均（切れたセル） %.2f 切れている歩の最大 %d 裏返り %d'%(r[0],r[1],np.mean((q/(h*h*w.g))[nc>0]),nc.max(),bad),'' if pv is None else '傾き %.2f'%(np.log(r[0]/pv[1])/np.log(N/pv[0])),flush=True);pv=(N,r[0])
