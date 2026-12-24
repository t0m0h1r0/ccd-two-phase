import sys,math,numpy as np,time
from fractions import Fraction as F
import gen,re
al={'ccd':F(-1,60),'c4':F(0)}[sys.argv[1]]
src=open('tb.py').read().split('\n'); i=[k for k,l in enumerate(src) if l.startswith('PIECE =')][0]; src[i]='PIECE = gen.pieces(AL_)'; src[i+1]=''
j=[k for k,l in enumerate(src) if l.startswith('KER =')][0]; src[j]=re.sub(r'^KER = \[.*?\];','KER = gen.ker(AL_);',src[j])
src='\n'.join(src).split('if __name__')[0]; G=dict(__name__='tb',gen=gen,AL_=al,__file__='tb.py'); exec(compile(src,'tb','exec'),G)
print(sys.argv[1],'phi',G['phi'](np.array([0.,1.,2.]),0),flush=True); rng=np.random.default_rng(31); t0=time.time()
for r in (2.346,2.6,3.066):
    best=(0,0,0,0)
    for q in range(int(sys.argv[2])):
        th=rng.uniform(.002,math.pi/4) if q%2 else math.exp(rng.uniform(math.log(.02),math.log(math.pi/4))); d=rng.uniform(1.95,2.7)
        try: m,A,B=G['rows'](th,d,rng.uniform(0,r),r)
        except AssertionError: print('assert',th); raise
        v=math.sqrt(A*B)
        if v>best[0]: best=(v,th,d,m)
    print(' r %.3f  max sqrt(AB) %.4f (θ %.3f d %.3f m %.3f)  %.0fs'%(r,*best,time.time()-t0),flush=True)
