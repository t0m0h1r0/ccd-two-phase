from cmp5 import *
import json
EPS=2.2e-16
out={}
Ns=(32,64,128,256)
def condK(K):
    ev=np.linalg.eigvalsh((K+K.T)/2); ev=np.sort(ev); pos=ev[ev>1e-9*ev.max()]; return float(ev.max()/pos.min())
for alpha in (0.25,0.5,0.1):
    for name in ('Kmu','K0','K0+J1','KG_g','KG_full'):
        for test in (1,2,3):
            rows=[]
            for N in Ns:
                cs=Case(N,alpha); K,rf=operators(cs)[name]
                r=evaluate(cs,name,K,rf,test); r['cond']=condK(K); u=exact(cs,test)[0]
                r['floor']=10*EPS*r['cond']*float(np.abs(u-u.mean()).max()); r['N']=N
                rows.append(r)
            e=[r['err'] for r in rows]; sl=slopes(e)
            rn=[r['res_near'] for r in rows]; slr=slopes(rn)
            rec=dict(rows=rows,err_slopes=sl,res_near_slopes=slr)
            out["a%.2f_%s_t%d"%(alpha,name,test)]=rec
            print("a=%.2f %-8s t%d err="%(alpha,name,test),["%.2e"%x for x in e],"slopes",["%.2f"%s for s in sl],"| res_near",["%.2e"%x for x in rn],"slopes",["%.2f"%s for s in slr],"| res_far N256 %.2e | floor N256 %.1e | cond N256 %.1e | rhs_sum/rhsmax %.1e"%(rows[-1]['res_far'],rows[-1]['floor'],rows[-1]['cond'],rows[-1]['rhs_sum']/max(1e-300,1)),flush=True)
json.dump(out,open("main_out.json","w"),indent=1)
print("DONE")
