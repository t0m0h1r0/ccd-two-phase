from grpown import *
P=int(sys.argv[1]);lo=int(sys.argv[2]);o=[];z=0
for p in range(-P,P+1):
    for q in range(-P,P+1):
        if gcd(p,q)!=1 or not lo<=max(abs(p),abs(q)) or (abs(p),abs(q)) in((0,1),(1,0),(1,1)): continue
        r=run((p,q))
        if r is None or not r[1]: z+=1; continue
        o.append((r[0],len(r[1]),None if r[2] is None else round(float(r[2][0]),1)))
print('行の無い向き',z,'行の在る向き',len(o),'失敗',[x for x in o if x[2] is None]); print('最大',max(o,key=lambda x:x[2] or 0),[x for x in o if (x[2] or 0)>20])
