import pv
from pv import *
import re
src=open('pv.py').read()
# 同じ射影で、跳び^2 の一番大きい面の場所と、射影の特異値を返す
src=src.split("if __name__")[0].replace("k=int(np.argmin(ar));return","globals()['LAST']=(m,J,vel,ar,s,M);k=int(np.argmin(ar));return")
ns={};exec(src,ns);P=ns['proj']
rng=np.random.default_rng(4)
for N in (8,16):
    o=[];n=0
    while len(o)<60 and n<600:
        n+=1;c=.45+.1*rng.random(2);R=.2+.1*rng.random();g=[(x*N)%1 for x in (c[0]+R,c[0]-R,c[1]+R,c[1]-R)]
        if min(min(x,1-x) for x in g)<.02: continue
        q=P(N,*c,R,1)
        if q: o.append((q[1]/R,tuple(c),R,q))
    o.sort(reverse=True)
    for r in o[:5]:
        a=P(N,*r[1],r[2],0);b=P(N,*r[1],r[2],1);m,J,vel,ar,s,M=ns['LAST'];h=1/N
        t=[(m.flen[i]*J[i]**2,m.ft[i]) for i in range(len(J)) if not(m.ft[i][0]=='e' and (m.ft[i][1] in m.arcs or len(m.Es[m.ft[i][1]])==1))];w,f=max(t,key=lambda u:u[0])
        k=f[1] if f[0]=='f' else m.Es[f[1]][0][0];pc=m.X[m.P[k]]*N;L=int(2*np.pi*r[2]/(2*h));sv=np.linalg.svd(M,compute_uv=0)
        print('N',N,'H/R %.1f 拘束なし %.2f 拘束の残り %.0e 特異値の比 %.0e'%(r[0],a[1]/r[2],b[3],sv[-1]/sv[0]),'一番の面の分 %.2f'%(w/b[1]),f[0],'小片の頂点(格子の単位)',np.round(pc-np.floor(pc.min(0)),3).tolist(),'面積/h² %.1e 弧の数 %d'%(ar[k]*N*N,sum(frozenset((m.P[k][i],m.P[k][(i+1)%len(pc)])) in m.arcs for i in range(len(pc)))),'中の最大 %.3g'%max(np.hypot(*vel[t]) for t,x in enumerate(m.tri) if x[0]==k))
