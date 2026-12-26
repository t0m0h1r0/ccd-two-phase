"""synthetic run set at N=48 in the real record layout, NTH per interval = argv[2]. Fit of the exact start field only; no real run is read."""
import sys, os, json, math, numpy as np
sys.path.insert(0,os.environ['K1DIR']); import real_kink1 as K
D=sys.argv[1]; npi=int(sys.argv[2]); N=48; L=K.lib(N); c0,P,y=K.fit_exact(N,0.)
NC=L['NC']; RM=L['RM']; off=tuple((K.centre(0.)-.5)*N)
def curve(M): return np.asarray(RM.make_c(NC, off, N, ax=1+5e-6*(M/96.)**-2))
for nm,M,f,cM in (('m12',12,.002*(12/96)**-2/64,12),('m24',24,.002*(24/96)**-2/64,24),('m48',48,.002*(48/96)**-2/64,48),('m96',96,.002/64,96),('deep48',48,.002*(48/96)**-2/64+1e-9,48)):
    d=os.path.join(D,nm); os.makedirs(d,exist_ok=True); tau=.075/M; cu=curve(cM)
    L_=[dict(head=dict(N=N,Nc=NC,M=M,r=1000.,mmu=100.,theta=.08,NTH=npi*NC,CASE='tgs',WT='mass',WL=1e-3,SGM=.1,R=.26,T=.075,tau=tau)), dict(rec=dict(k=0,e_L=1.)), dict(lines=dict(curve=2.6e-14,solve=9.4e-11,theta=3.7e-11,map=8.9e-16),CQ=.01)]
    for k in range(1,M+1): L_.append(dict(rec=dict(k=k,bad_w=0,ratio=[2.5,2.9],W_kappa=.3,stop=dict(curve=1e-15,curve_it=2,solve=1e-12,theta=1e-12,theta_it=1,map=1e-16),grad_L=1e-6,grad_H=2e-6)))
    for k in range(M+1): np.savez(d+'/s_%03d.npz'%k,c1=cu,y1=(1+f)*y)
    L_.append(dict(done=True)); open(d+'/log','w').write(''.join(json.dumps(x)+'\n' for x in L_))
    open(d+'/gate.jsonl','w').write(''.join(json.dumps(dict(k=k,grad=.01,grad_y0=.01,eta=0.,m=0.,qend=0.,kappa=[0.,0.],s=1e-12,st=0.,area=0.,omega=[0.,0.],gap=[0.,0.]))+'\n' for k in range(1,M+1)))
print('built',npi)
