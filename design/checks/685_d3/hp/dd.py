from o3 import *
import json
_,ph,ct,d=[p for p in places() if p[0]=='in r=20 vertex tangential'][0]
A=json.load(open('val_50.json'));B_=json.load(open('val_70.json'))
for m,c in(('trans',0.),('kink',(2*np.pi/72)**2)):
    for K in((2,19),(3,19)):
        w=run_old(ph,ct,4,d,1.8/72,c,sel=[K])[1]['eta']['worst']; k='%s %s'%(m,K); a,b=A[k],B_[k]
        mu=max(float(a['val']['mu1']),float(a['val']['mu2'])); print(k,'double mu %.2e s %.1e C2 %.8g ep %.1e'%(w[2],w[3],w[4],w[8]),'| 50:',a['val'],a['C2'],'| 70:',b['val'],b['C2'],'ratio %.1e'%(mu/w[2]))
