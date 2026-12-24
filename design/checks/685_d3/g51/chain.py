import numpy as np
from collections import deque
worst=0;bad=0;n=0
rng=np.random.default_rng(0)
for t in range(24):
    R=rng.uniform(20,40); e=rng.uniform(.8,1); cx,cy=rng.uniform(0,1,2); th=rng.uniform(0,np.pi)
    M=int(R)+14; I=np.arange(-M,M+1)
    X,Y=np.meshgrid(I-cx,I-cy,indexing='ij'); c,s=np.cos(th),np.sin(th)
    f=((X*c+Y*s)/R)**2+((-X*s+Y*c)/(R*e))**2-1
    for sg in (1,-1):
        ins=(sg*f<0) if sg==1 else (f>0)
        full=ins[:-1,:-1]&ins[1:,:-1]&ins[:-1,1:]&ins[1:,1:]
        near=np.zeros_like(full)
        idx=np.argwhere(full)
        # near boundary: some non-full within 2
        pts=[tuple(p) for p in idx if 10<p[0]<full.shape[0]-11 and 10<p[1]<full.shape[1]-11 and not full[p[0]-2:p[0]+3,p[1]-2:p[1]+3].all()]
        for p in pts[::3]:
            dist={p:0};q=deque([p])
            while q:
                a=q.popleft()
                if dist[a]>=54: continue
                for d in ((1,0),(-1,0),(0,1),(0,-1)):
                    b=(a[0]+d[0],a[1]+d[1])
                    if 0<=b[0]<full.shape[0] and 0<=b[1]<full.shape[1] and full[b] and b not in dist: dist[b]=dist[a]+1;q.append(b)
            for i in range(-8,9):
                for j in range(-8,9):
                    if i*i+j*j<=64:
                        b=(p[0]+i,p[1]+j)
                        if full[b]:
                            n+=1
                            if b not in dist: bad+=1
                            else: worst=max(worst,dist[b]-abs(i)-abs(j))
print('pairs',n,'bad',bad,'max extra over Manhattan',worst)
