from blk import *
from math import gcd
R=(2.346,2.5,2.7,2.9,3.066); WL=(.5,1/1001,1000/1001); al=[]
T=[(a,b,False,None,0) for b in range(2,10) for a in range(1,b) if gcd(a,b)==1]+[(s,1.,True,None,0) for s in(.003,.02,.07,5**.5-2,.34,2**.5-1,.501,.62,3**.5-1,.86,.9271,.985)]+[(1,1,False,'45',k) for k in(1,2,3,5,10)]+[(0,1,False,'par',k) for k in(1,2,3,5,10,15)]
for a,b,s,kd,k in T:
    v=[];one=[]
    for r in R:
        for o in range(8):
            P=pair(a,b,r,o/8,16,s,kd,k); one.append(beta(*P,.5,one=True))
            for w in WL: x=beta(*P,w); v.append((x,x/beta(*P,w,noV=True),r,o/8,w))
    m=min(v); lng=[beta(*pair(a,b,m[2],m[3],M,s,kd,k),m[4]) for M in(24,36)]
    byw=[min(x[0] for x in v if x[4]==w) for w in WL]; al.append((m[0],str((a,b,kd,k))))
    print(round(a,3),b,kd or '',k or '','β_K %.4f r %.3f ずれ %.3f w_L %.3f'%(m[0],*m[2:]),'比の最小 %.3f'%min(x[1] for x in v),'w別 %.3f %.3f %.3f'%tuple(byw),'M=24,36: %.4f %.4f'%tuple(lng),'| 相1つ・p,q 合わせ %.1e'%min(one),flush=True)
print('最小',sorted(al)[:4],'MB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024)
