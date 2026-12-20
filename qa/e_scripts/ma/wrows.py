from ma import *
import json
out={}
for name,comp in (("w2only",(1.0,0.0)),("w3only",(0.0,1.0))):
    for N in (64,256):
        cf=Cfg(N,comp=comp); ue=cf.vex(cf.nodes,cf.T); fl=1e-10*np.abs(ue).max(); U={}
        for K in (8,16,32,64,128,256,512):
            un,c,ints,d=cf.run(K); U[K]=(un,cf.errors(un,c,ints)['E'])
        D={K:float(np.abs(U[K][0]-U[2*K][0]).max()) for K in (8,16,32,64,128,256)}
        ps=[(K,float(np.log2(D[K]/D[2*K])) if D[K]>=3*fl and D[2*K]>=3*fl else None) for K in (16,32,64,128)]
        out["%s_%d"%(name,N)]=dict(E={K:U[K][1] for K in U},D=D,slopes=ps,floor=fl)
        print(name,N,"E",["%.2e"%U[K][1] for K in U],"p_t",[(K,None if p is None else round(p,3)) for K,p in ps],"Ct",["%.4g"%(D[K]*K*K) for K in (64,128)],flush=True)
json.dump(out,open("wrows_out.json","w"),indent=1,default=str)
