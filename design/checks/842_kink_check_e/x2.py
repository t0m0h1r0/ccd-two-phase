"""kink2 parts and E's earlier parts (read_colT.dsnu, rt.py R_of formula) on the same files. argv: DIR"""
import sys, os, json, math, numpy as np
W2=os.environ['K2DIR']; sys.path.insert(0,W2)
import kink2_real as K2, read_kink2 as R2
D=sys.argv[1]; N=24; X=K2.Ctx(N); a,b,r=D+'/a',D+'/b',D+'/r'
bk=K2.CrestBackend(X,R2.read_log); v=bk.diff9(a,b,r); lg=R2.read_log(b+'/log'); gj=R2.gj_of(b)
ok,rows=R2.gate(lg,3,N,128,gj)
out=dict(cols={}, Q=dict(Q1L=R2.q1(lg,'L'),Q1H=R2.q1(lg,'H'),Q2=K2.q2_of(X,b,3,.025)), R=R2.R_of(gj,.025,N)*N**4, gate_fail=[x[0]+' '+x[2] for x in rows if not x[1]], notes=bk.notes)
m=dict(L_='L',H_='H',I_='I')
for j,t in enumerate(('T/3','2T/3','T'),1):
    for p in 'LHI': out['cols'][f'{p}|{t}']=v[R2.CN((p,j))]
# E: read36 diff's interface line
src=os.path.join(os.path.dirname(os.path.abspath(__file__)),'colT.py'); sys.path.append(os.path.dirname(src)); import colT as C
def Edsnu(ca,cb): s=np.arange(1024)*len(cb)/1024; return C.dsnu(ca, X.evalz(cb,s))
e={}
for j,t in enumerate(('T/3','2T/3','T'),1):
    ca=np.load(a+'/s_%03d.npz'%j)['c1']; cb=np.load(b+'/s_%03d.npz'%j)['c1']; e[t]=Edsnu(ca,cb)
    ch=np.abs(C.basis(np.arange(64)*len(cb)/64,len(cb))@cb - X.evalz(cb,np.arange(64)*len(cb)/64)).max(); out.setdefault('basis_dev',[]).append(float(ch))
out['E_I']=e; out['E_circ']=Edsnu(np.load(D+'/circ2.npy'),np.load(D+'/circ1.npy'))
# rt.py / read36.py R_of formula, verbatim
tau=.025; h=1/N; u=tau*h**4; g=gj
out['E_R']=(math.sqrt(sum(x['eta']**2 for x in g)/tau) + sum(x['m']+x['qend']+x['s']+x['st']+x['area']+sum(x['kappa'])*(1+tau*h**-1.5)+sum(x['omega'])+sum(x['gap'])*u for x in g))/h**4
json.dump(out,open(D+'/k2.json','w'),default=float); print('k2 done')
