from bl import *
from math import gcd
import json
dirs=[(a,b,False) for b in range(2,10) for a in range(1,b) if gcd(a,b)==1]+[(s,1.,True) for s in(5**.5-2,2**.5-1,3**.5-1,.9271)]
R=(2.346,2.5,2.7,2.9,3.066); res={}
for a,b,s in dirs:
    v=[(o[1],o[0],r,k/8) for r in R for k in range(8) for o in[model(a,b,r,k/8,16,s)]]
    m=min(v); q=min(x[0]/x[1] for x in v); c=model(a,b,m[2],m[3],24,s); d=model(a,b,m[2],m[3],36,s) if (a,b) in((1,2),(1,3),(2,3)) else None
    res[str((a,b))]=dict(min=m,ratio=q,M24=c[:2],M36=d and d[:2]); print((round(a,3),b),'β_L %.4f (β0 %.4f, r %.3f, ずれ %.3f) 比の最小 %.3f | M=24: %.4f'%(m+(q,c[1])),'M=36: %.4f'%d[1] if d else '',flush=True)
    byr={r:min(x[0] for x in v if x[2]==r) for r in R}; res[str((a,b))]['byr']=byr
json.dump(res,open('bl.json','w'),default=float); print('全体の最小',min(r['min'][0] for r in res.values()),'MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024)
