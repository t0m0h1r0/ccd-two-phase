from g2 import *
def P(x,t): return abs(mp.fsum(phi(x-m)*mp.expj(m*t) for m in range(-5,8)))**2
ths=[mp.pi*i/24 for i in range(1,25)]
base={t:mp.fsum(w*P(x,t) for x,w in zip(G,W)) for t in ths}; prev=None
for ds in ('0.5','0.3','0.2','0.1','0.05','0.02','0.008','0.004','0.002'):
    d=mp.mpf(ds); D=[(mp.fsum(w*P(x+d,t) for x,w in zip(G,W))/base[t]-1,float(t)) for t in ths]
    lo,hi=min(D),max(D); s='' if prev is None else 'slope(th=pi) %.2f'%float(mp.log(abs(prev[1]/D[-1][0]))/mp.log(prev[0]/d)); prev=(d,D[-1][0])
    print('d',ds,'rel min %s at %.2f  max %s at %.2f  neg %d/24'%(mp.nstr(lo[0],4),lo[1],mp.nstr(hi[0],4),hi[1],sum(z[0]<-mp.mpf(10)**-40 for z in D)),s,flush=True)
