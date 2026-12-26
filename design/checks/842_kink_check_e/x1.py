"""synthetic states in the real record layout (tk.py keys); kink1 parts on them. argv: DIR. No real run is read."""
import sys, os, json, math, numpy as np
W1=os.environ['K1DIR']; sys.path.insert(0,W1)
import real_kink1 as K, read_kink1 as RK
D=sys.argv[1]; N=24; M=3; L0=K.lib(N)
if os.environ.get("PADFIX"): L0["R"].Space.PAD=1
def mk(name, dt):
    d=os.path.join(D,name); os.makedirs(d,exist_ok=True); tau=.075/M
    fits=[K.fit_exact(N, K.TEND*j/3+dt) for j in (1,2,3)]
    L=[dict(head=dict(N=N,Nc=16,M=M,r=1000.,mmu=100.,NTH=2048,CASE='tgs',WT='mass',SGM=.1,T=.075,tau=tau)), dict(rec=dict(k=0,e_L=0.)), dict(lines=dict(curve=1e-13,solve=1e-9,theta=1e-9,map=8e-16),CQ=.01)]
    for k,(c,P,y) in enumerate(fits,1):
        S=P['S']
        np.savez(d+'/s_%03d.npz'%k,c1=c,y1=y); np.savez(d+'/st_%03d.npz'%k,cm=c,ym=y,t=0.)
        L.append(dict(rec=dict(k=k,bad_w=0,ratio=[2.5,2.9],W_kappa=.3,stop=dict(curve=1e-15,curve_it=2,solve=1e-11,theta=1e-11,theta_it=1,map=1e-16),grad_L=K.gradm(S,y,K.TEND*k/3,'L'),grad_H=K.gradm(S,y,K.TEND*k/3,'H'))))
    L.append(dict(done=True))
    open(d+'/log','w').write(''.join(json.dumps(x)+'\n' for x in L))
    open(d+'/gate.jsonl','w').write(''.join(json.dumps(dict(k=k,grad=.01,grad_y0=.01,eta=1e-9*k,m=2e-9,qend=3e-9,kappa=[4e-10,5e-10],s=6e-9,st=7e-9,area=8e-10,omega=[9e-10,1e-9],gap=[.11,.12]))+'\n' for k in (1,2,3)))
    return d
a,b,r=mk('a',4e-5),mk('b',0.),mk('r',-2e-5)
B=RK.RealBackend(); v=B.cols(a,b,r); q=B.q_here(b); gj=RK.load_gate(b)
out=dict(cols={f'{n}|{t}':v[(t,n)] for t,n in RK.COLS}, Q=q, R=RK.R_of(gj,.025,N)*N**4)
for name,fn in (('progress',lambda:RK.progress(b)['ok']),('gate',lambda:RK.gate(b,N,M,128))):
    try: out[name]=fn()
    except Exception as e: out[name]=type(e).__name__+': '+str(e)
# concentric circles: table quantity (normal distance) is zero; curve perturbed by mode 3
L=K.lib(N); t4=L['t4']; off=tuple((K.centre(0.)-.5)*N); cc={}
for nm,rad in (('1',K.RAD),('2',K.RAD*1.01)): t4.R0=rad; cc[nm]=np.asarray(t4.make_c(L['NC'],off,N))
t4.R0=K.RAD; np.save(D+'/circ1.npy',cc['1']); np.save(D+'/circ2.npy',cc['2']); out['circ']=K.dsnu_diff(cc['2'],cc['1'])
json.dump(out,open(D+'/k1.json','w')); print('k1 done')
