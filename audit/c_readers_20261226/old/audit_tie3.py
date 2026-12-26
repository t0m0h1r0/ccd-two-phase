import numpy as np
exec(open('audit_tie2.py').read().split("rng=np.random.default_rng(5)")[0])
def lag(k,x):
    t=1.0
    for m in range(6):
        if m!=k: t*=(x-m)/(k-m)
    return t
def tally(inner,outer):
    ok=convolve2d(inner.astype(int),np.ones((6,6),int),mode='valid')==36
    cnt={}; ssum={}
    idx=list(zip(*np.nonzero(outer)))
    for j in idx:
        b=best_loc(j,ok)
        if b is None: continue
        key,dx,dy=b[0],b[1],b[2]
        lx,ly=key[2],key[3]
        for ix in range(6):
            for iy in range(6):
                node=(lx+ix,ly+iy)
                e=abs(lag(ix,j[0]-lx)*lag(iy,j[1]-ly))
                cnt[node]=cnt.get(node,0)+1; ssum[node]=ssum.get(node,0)+e
    return max(cnt.values()),max(ssum.values()),max(abs(lag(ix,j[0]-lx)*lag(iy,j[1]-ly)) for ix in range(6) for iy in range(6))
rng=np.random.default_rng(11)
print("config: max #outer j per inner node, max sum_j|e_ij|")
for th in (0,0.3,np.pi/4,1.2):
    n=np.array([np.cos(th),np.sin(th)]); s0=n @ np.array([30,30])+0.37
    inner,outer=classify_hp(60,th,s0); print("halfplane th=%.2f"%th,tally(inner,outer)[:2])
for R in (12,24,48):
    for phase in ('L','H'):
        nxx=int(2*R+40); cx,cy=nxx/2+0.31,nxx/2+0.17
        inner,outer=classify(nxx,R,cx,cy,phase); print("R=%d %s"%(R,phase),tally(inner,outer)[:2])
