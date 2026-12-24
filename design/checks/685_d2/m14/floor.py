import json
for N,M in ((24,32),(36,72),(48,128)):
    R=[json.loads(l)["rec"] for l in open(f"EXT_A/scratch-r2/jobs/r3o2_T_{N}_m{M}/log") if l.startswith('{"rec"')]
    J=[(R[k+1]["E_step"]["before"]-R[k]["E_step"]["after"],k) for k in range(1,M)]
    print(N,"max pos %.2e k=%d"%max(J),"max neg %.2e k=%d"%min(J),"pos>1e-14:",sum(j>1e-14 for j,_ in J),"neg<-1e-14:",sum(j<-1e-14 for j,_ in J),"q_end",R[M//2].get("q_end"),"npts",R[2]["npts"])
