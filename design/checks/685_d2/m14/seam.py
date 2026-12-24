import sys, json, time
A="EXT_A/"; sys.path[:0]=[A+"scratch-r2",A+"scratch-ba"]
import numpy as np, r3o2 as D
T3,RM,G=D.T3,D.RM,D.G; D.setup(); N,NC,TAU=D.N,D.NC,D.TAU; rho=T3.rho
job=sys.argv[1]; k4=int(sys.argv[2]); k=D.M*k4//4
rec={r["k"]:r for r in (json.loads(l)["rec"] for l in open(job+"/log") if l.startswith('{"rec"'))}
z=rec[k-1]["curve"]; c0=np.array(z[0])+1j*np.array(z[1]); st=np.load(f"{job}/s_stage{k4}.npz"); e=np.load(f"{job}/s_k{k4}.npz"); c1,y1=e["c"],e["y"]
Sm=RM.space(st["cm"])["S"]; ym=st["ym"]; S1=RM.space(c1)["S"]
def s(x,z,w,ph):
    u,v,bad=T3.vel(S1,ph,y1,x,z); return rho[ph]*np.array([w@u,w@v,w.sum(),w@(u*u+v*v)]), int(np.sum(bad))
print(json.dumps(dict(N=N,k=k,tau=TAU,rho=rho,theta=T3.THETA,ngq=T3.NGQ,curve_check=float(np.abs(np.array(rec[k]["curve"][0])+1j*np.array(rec[k]["curve"][1])-c1).max()))),flush=True)
for ng,nc in ((12,24),(18,24),(12,32)):
    t0=time.time(); p0=G.points(c0,[(0,0)],ng,nc); p1=G.points(c1,[(0,0)],ng,nc); o=dict(ng=ng,nc=nc)
    for nm in ("new","old","old_noTheta"): o[nm]={}
    bad=0
    for ph in "LH":
        x,zz,w=p0[ph]; X,Z=T3.flow(Sm,ph,ym,x,zz,TAU)[:2]; Xt,Zt,r=T3.fit_theta(Sm,ph,ym,c0,c1,TAU,X,Z)
        for nm,a in (("new",p1[ph]),("old",(Xt,Zt,w)),("old_noTheta",(X,Z,w))): v,b=s(*a,ph); o[nm][ph]=v.tolist(); bad+=b
        o["thmax_"+ph]=float(np.hypot(Xt-X,Zt-Z).max())
    f=lambda n:np.array(o[n]["L"])+np.array(o[n]["H"]); a,b,c=f("new"),f("old"),f("old_noTheta"); Sc=np.sqrt(a[2]*a[3])
    o.update(bad=bad,S=Sc,mass_rel=float((a[2]-b[2])/a[2]),d=((a-b)[:2]/Sc).tolist(),d_noTheta=((a-c)[:2]/Sc).tolist(),rel=float(np.hypot(*(a-b)[:2])/Sc),rel_noTheta=float(np.hypot(*(a-c)[:2])/Sc),P=(a[:2]/Sc).tolist(),dE=float((a[3]-b[3])/a[3]),secs=time.time()-t0)
    print(json.dumps(o),flush=True)
