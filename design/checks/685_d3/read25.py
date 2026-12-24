"""定理 R の結びの和が読む長さ（線に沿う向き、h = 1）。道具 tie_box の札の決まり・区間 J の作り（exact）を、角・距離・位相・r の標本で直に数え、紙の上界と比べる。"""
import math, numpy as np, tie_box as T
def used(th,d):
    n,t=T.frame(th)
    if d-2*(n[0]+n[1])<=0 or d>=3*(n[0]+n[1]): return [],[]
    ok=d+T.AL*n[0]+T.BE*n[1]<=1e-13; b=T.RK[ok].min()
    ch=[T.PT[q][2:] for q in np.flatnonzero(ok&(T.RK==b))]; cand=[T.PT[q][2:] for q in np.flatnonzero(T.RK<=b)]
    return ch,cand
def hull(o,th,sg,r):
    z,w=T.stencil(*o); s=z @ T.frame(th)[1]; lo,hi=1e9,-1e9
    for sh in (0.,.5):
        e=math.floor((s.min()-sg)/r-sh)+sh-T.PAD; ne=int(math.ceil((s.max()-s.min()+1e-6)/r))+1+2*T.PAD
        lo=min(lo,sg+e*r); hi=max(hi,sg+(e+ne)*r)
    return lo,hi
def scan(r,ths):
    a=b=tag=0.; pats=set()
    for th in ths:
        n,t=T.frame(th); lo,hi=2*(n[0]+n[1]),3*(n[0]+n[1])
        ds=np.r_[np.linspace(lo+1e-9,hi-1e-9,400), lo+np.linspace(1e-6,8*math.sin(th)+1e-6,60)]; done=set()
        for d in ds:
            ch,cand=used(th,d)
            for o in ch:
                if o not in done:
                    done.add(o); pats.add(o)
                    for sg in np.linspace(0,r,160,endpoint=False): x,y=hull(o,th,sg,r); a=min(a,x); b=max(b,y)
            for o in cand:
                if ('c',)+o not in done:
                    done.add(('c',)+o); c=np.array([(o[0]+i,o[1]+j) for i in (0,5) for j in (0,5)]) @ t; tag=max(tag,np.abs(c).max())
    return a,b,tag,pats
small=np.r_[1e-9,np.geomspace(1e-4,.015,12)]
bands=[(2.346,2.356),(2.356,2.406),(2.406,2.5),(2.5,2.6),(2.6,2.7),(2.7,2.8),(2.8,2.9),(2.9,3.0),(3.0,3.066)]
# 道具の行：tie_box.exact の J と一致
import random; random.seed(1); e=0
for _ in range(200):
    th=random.uniform(1e-3,.78); r=random.uniform(2.35,3.06); n,_t=T.frame(th); d=random.uniform(2.001,2.999)*(n[0]+n[1]); sg=random.uniform(0,r); m,x,y=T.exact(th,d,sg,r); H=[hull(o,th,sg,r) for o in used(th,d)[0]]; e+= not any(abs(x-p)<1e-9 and abs(y-q)<1e-9 for p,q in H)
print('tool row: mismatch with exact J',e,'of 200')
for lo,hi in bands:
    A=B=G=0;P=set()
    for r in np.linspace(lo,hi,5):
        a,b,g,p=scan(r,small); A=min(A,a);B=max(B,b);G=max(G,g);P|=p
    L=B-A; print('r [%.3f, %.3f] J [%.2f, %.2f] L %.2f (paper %.2f) tag %.2f | read %.1f (paper %.1f) margin %.1f'%(lo,hi,A,B,L,18.2+7*hi,G,2*(L+G),2*(18.2+7*hi+8.2),2/math.sin(.015)-2*(18.2+7*hi+8.2)),flush=True)
print(sorted(P))
ths=np.linspace(.015,math.pi/4,60)
for r in (2.346,2.406,3.066):
    a,b,g,p=scan(r,ths); print('all angles >= .015: r',r,'L %.2f tag %.2f read %.1f'%(b-a,g,2*(b-a+g)))
