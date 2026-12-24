import json,sys
for N,M in ((24,32),(36,72),(48,128)):
    R=[json.loads(l)["rec"] for l in open(f"EXT_A/scratch-r2/jobs/r3o2_T_{N}_m{M}/log") if l.startswith('{"rec"')]
    if N==24: print(sorted(R[-1].keys()))
    for k in (1,M//4,M//2,3*M//4,M):
        r=R[k]; print(N,k,"bad_w",r.get("bad_w"),"theta",r.get("theta"),"seam",r.get("seam"),"mom",r.get("mom"),"area",r.get("area"),"its",r.get("map_its"),"secs",round(r["secs"]-R[k-1].get("secs",0),1) if k>1 else "")
