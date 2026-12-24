from pv import *
import pv
def capv(N,R,con): # 一番小さい小片 = 帽子
    return proj(N,.5,.5,R,con)
for N,k in ((8,2),(8,3),(16,4),(16,6)):
    for con in (0,1):
        o=[]
        for e in (1e-1,1e-2,1e-3,1e-4,1e-5):
            R=k/N+e/N;q=proj(N,.5,.5,R,con);o.append((e,q,2*np.sqrt(2*R*e/N)))
        print('N',N,'k',k,'M_T' if con else '拘束なし','φ',['%.3g'%x[1][0] if x[1] else '除' for x in o],'H',['%.3f'%x[1][1] if x[1] else '除' for x in o],'h/ℓ',['%.3g'%(1/N/x[2]) for x in o],'面積/h²',['%.0e'%x[1][2] if x[1] else '' for x in o])
        g=[x for x in o if x[1]]
        if con: print('   φ の傾き',['%.2f'%np.log10(a[1][0]/b[1][0]) for a,b in zip(g[1:],g[2:])],'H の増え ÷ (h²/ℓ)',['%.2f'%((x[1][1]-g[0][1][1])/(1/N**2/x[2])) for x in g[1:]],flush=True)
rng=np.random.default_rng(4)
for N in (8,16):
    H=[];n=0
    while len(H)<60 and n<600:
        n+=1;c=.45+.1*rng.random(2);R=.2+.1*rng.random();g=[(x*N)%1 for x in (c[0]+R,c[0]-R,c[1]+R,c[1]-R)]
        if min(min(x,1-x) for x in g)<.02: continue
        q=proj(N,*c,R,1)
        if q: H.append(q[1]/R)
    print('乱数 N',N,len(H),'/',n,'H/R 中央値 %.2f 最大 %.2f'%(np.median(H),max(H)),flush=True)
