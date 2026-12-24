import json,statistics as st,math
P={}
for N,M in ((24,32),(36,72),(48,128)):
    R=[json.loads(l)["rec"] for l in open(f"EXT_A/scratch-r2/jobs/r3o2_T_{N}_m{M}/log") if l.startswith('{"rec"')]
    J=[(k,R[k+1]["E_step"]["before"]-R[k]["E_step"]["after"]) for k in range(1,M)]
    own=max(abs(R[k]["E"]/R[k]["E_step"]["after"]-1) for k in range(1,M))
    a=sorted(abs(j) for _,j in J); P[N]=dict(med=st.median(a),mx=a[-1],s=sum(j for _,j in J),sa=sum(a),med1=st.median([abs(j) for k,j in J if k<=M//2]))
    print(N,"steps",len(J),"E",R[1]["E"],"own/after-1 max",f"{own:.1e}","median %.2e max %.2e min %.2e"%(P[N]["med"],a[-1],a[0]),"pos",sum(j>0 for _,j in J),"neg",sum(j<0 for _,j in J),"sum %.2e sum|.| %.2e first-half median %.2e"%(P[N]["s"],P[N]["sa"],P[N]["med1"]))
    for q in (1,2,4): 
        k=M*q//4
        if k<M: print("   k",k,"%.3e"%J[k-1][1])
for q in ("med","med1","mx","sa"): print(q,[round(math.log(P[a][q]/P[b][q])/math.log(b/a),2) for a,b in ((24,36),(36,48),(24,48))])
