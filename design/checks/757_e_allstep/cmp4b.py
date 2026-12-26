"""E: the original lines L1-L4 of #729 (all-step column, as tightened in 8015669316) applied to the existing records. Post hoc."""
import json, pickle, numpy as np, sys
import os; sys.path.insert(0, os.environ['STEPDIR'])
O=os.environ['OLDRUN']; N=os.environ['NEWRUN']; R=.26
def load(d):
    r=[json.loads(l) for l in open(d+'/log')]; return [x['rec'] for x in r if 'rec' in x], {g['k']:g for g in map(json.loads, open(d+'/gate.jsonl'))}
ro,go=load(O); rn,gn=load(N); a=pickle.load(open('l4_old.pkl','rb')); b=pickle.load(open('l4_new.pkl','rb'))

from curve import evalz
K=range(25)
for n in ('e_L','e_H','grad_L','grad_H'):
    v=[abs(rn[k][n]/ro[k][n]-1) for k in K if ro[k].get(n)]; print('L1 %s: step12 %.2e max %.2e'%(n, abs(rn[12][n]/ro[12][n]-1), max(v)))
du=[]; dc=[]; s=np.arange(0,16,1/64)
for k in K:
    x=np.load('%s/s_%03d.npz'%(O,k)); y=np.load('%s/s_%03d.npz'%(N,k)); M=a[k]['M']; d=y['y1']-x['y1']; du.append(np.sqrt(d@(M@d)/(x['y1']@(M@x['y1'])))); dc.append(np.abs(evalz(y['c1'],s)-evalz(x['c1'],s)).max()/R)
print('L2 |du|_M/|u|_M max %.2e (step %d) <=1e-10: %s'%(max(du), int(np.argmax(du)), max(du)<=1e-10))
print('L2 max|dc|/R max %.2e <=1e-11: %s'%(max(dc), max(dc)<=1e-11))
dev=lambda r,k: (abs(r[k]['area']/r[0]['area']-1), abs(r[k]['mass_L']/r[k]['area']-1))
for i,nm in enumerate(('area drift','mass/area-1')):
    o=np.array([dev(ro,k)[i] for k in K]); n=np.array([dev(rn,k)[i] for k in K]); print('L3 %s: old max %.2e new max %.2e, max(new-old) %.2e <=1e-13: %s'%(nm,o.max(),n.max(),(n-o).max(),(n-o).max()<=1e-13))
for n in ('q_mid','q_end'):
    bad=[k for k in K if n in ro[k] and not rn[k][n]<=max(10*ro[k][n],1e-13)]; print('L3 %s: new<=max(10 old,1e-13) every step: %s; max new %.2e old %.2e'%(n, not bad, max(rn[k].get(n,0) for k in K), max(ro[k].get(n,0) for k in K)))
de=max(abs(rn[k]['E']/ro[k]['E']-1) for k in K); print('L3 E rel diff %.2e <=1e-10: %s'%(de, de<=1e-10))
for n in ('npts','rows','bad_w','its','map_its'):
    bad=[k for k in K[1:] if ro[k][n]!=rn[k][n]]; print('L4 record %s equal every step: %s'%(n, not bad), '' if not bad else bad[:5], '| values', ro[1][n], ro[24][n])
for n in ('cut','nodes','off','lut','ext','ndof','Eshape','Epat','npts','dropn','rows'):
    bad=[k for k in K if a[k][n]!=b[k][n]]; print('L4 rebuilt %s equal every state: %s'%(n, not bad), '' if not bad else (len(bad),bad[:6]))
print('keys old', a[0]['keys'], '\nkeys new', b[0]['keys'], '\nZ', a[0]['Zinfo'], a[0]['Zshape'], '|', b[0]['Zinfo'], b[0]['Zshape'], '| dropn', a[0]['dropn'], b[0]['dropn'], '| rows', a[0]['rows'], b[0]['rows'])
ar=max(abs(a[k]['area'][p]-b[k]['area'][p])/abs(a[k]['area'][p]) for k in K for p in 'LH'); print('L4 point-weight sum per phase rel diff %.2e'%ar)
