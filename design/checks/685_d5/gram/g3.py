from g2 import *
import math
p=None
for ds in ('0.01','0.005','0.0025','0.00125','0.0006','0.0003','0.0001'):
    d=mp.mpf(ds); Td=tab(d); o=[]
    for t in [mp.mpf(1)/100]+[mp.pi*i/16 for i in range(1,17)]:
        M=A(d,t,Td); o.append((mp.log(max(abs(z) for z in mp.eig(M,left=False,right=False)))/d,mp.log(mp.svd_c(M,compute_uv=False)[0])/d,float(t)))
    r=max(o); nn=max(z[1] for z in o)
    print('d',ds,'rate(eig)/cell %s at th %.2f  rate(norm)/cell %s'%(mp.nstr(r[0],5),r[2],mp.nstr(nn,5)),'' if p is None else 'slopes %.2f %.2f'%(float(mp.log(p[0]/r[0])/mp.log(p[2]/d)),float(mp.log(p[1]/nn)/mp.log(p[2]/d))),flush=True); p=(r[0],nn,d)
