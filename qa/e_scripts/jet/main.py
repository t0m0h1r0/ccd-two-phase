from gal3 import *
import json
Ns=(32,64,128,256); out={}
for s in ("CCD","Pade6","Exp6"):
    for t in (1,2,3):
        r=[solve(N,s,t) for N in Ns]; E=[x['E'] for x in r]; fl=1e-10*r[0]['umax']
        sl=[ (float(np.log2(E[i]/E[i+1])) if (E[i]>=3*fl and E[i+1]>=3*fl) else None) for i in range(3)]
        Sn=[x['S_near'] for x in r]; ss=[float(np.log2(Sn[i]/Sn[i+1])) if Sn[i+1]>0 else float('nan') for i in range(3)]
        out["%s_t%d"%(s,t)]=dict(rows=r,slopes=sl,floor=fl)
        print("%-5s t%d E="%(s,t),["%.2e"%e for e in E],"slopes",[("%.2f"%q if q is not None else "floor") for q in sl],"floor %.1e | E_near/E_far(N128)=%.2f | S_near"%(fl,r[2]['E_near']/max(r[2]['E_far'],1e-300)),["%.1e"%x for x in Sn],"slopes",["%.2f"%q for q in ss],flush=True)
json.dump(out,open("main_out.json","w"),indent=1); print("DONE")
