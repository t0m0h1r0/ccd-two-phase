from m3 import *
rng=np.random.default_rng(5)
def scan(lab,confs,ns=6):
    out=np.zeros(5);
    for cf in confs:
        m=Mod(*cf);nt=len(m.tri);nf=len(m.flen);S=m.flen
        for q in range(ns):
            b=rng.standard_normal((nt,2));g=rng.standard_normal(nf)
            if q%3==1: b*=0
            if q%3==2: g*=0; 
            if q>=3:   # 短い辺の近くだけに荷重
                k=np.argmin(m.elen);x=np.mean(m.X[list(m.E[k])],0)
                b*=np.array([[np.hypot(*(t[3]-x))<1.5*m.h] for t in m.tri])
                near=[]
                for t in m.ft:
                    y=np.mean(m.X[list(t[1])],0) if t[0]=='e' else m.X[m.P[t[1]][t[2]]]
                    near.append(np.hypot(*(y-x))<1.5*m.h)
                g*=near
            psi,dt,p,c=m.solve(b,g);r=m.read(b,dt,p);out=np.maximum(out,[r[0],r[1],r[2],r[4]*m.elen.min()/m.elen.min(),c])
    print(lab,'S1 %.3g S2 %.3g 局所 %.3g max|p|/z2 %.3g 整合 %.1e'%tuple(out),flush=True)
print('A 節点から eps h（斜めに通る）')
for N in (8,16):
    for eps in (1e-1,1e-2,1e-3,1e-4,1e-5):
        cf=[]
        for sg in (1,-1):
            for (cx,cy) in ((.5131,.4873),(.4711,.5307)):
                nd=np.array([round((cx+.19)*N)/N,round((cy+.19)*N)/N]);cf.append((N,cx,cy,np.hypot(nd[0]-cx,nd[1]-cy)+sg*eps/N))
        scan('N=%d eps=%g'%(N,eps),cf)
print('A 先端 (内 +, 外 -)')
for eps in (1e-1,1e-2,1e-3,1e-4,1e-5): scan('N=8 eps=%g'%eps,[(8,.5,.5,2/8+sg*eps/8) for sg in (1,-1)]+[(8,.5,.5,3/8+sg*eps/8) for sg in (1,-1)])
print('A 乱数の中心 60 通り'); scan('N=8',[(8,.5+.1*rng.random(),.5+.1*rng.random(),.2+.1*rng.random()) for _ in range(60)],3)
scan('N=16',[(16,.5+.1*rng.random(),.5+.1*rng.random(),.2+.1*rng.random()) for _ in range(20)],3)
print('B 先端（滑らかな体積力、相ごとに 1:3）')
for N,kk in ((8,2),(12,4)):
  for lab,sg in (('内',1),('外',-1)):
    pv=None
    for eps in (1e-2,1e-3,1e-4,1e-5,1e-6):
        h=1/N;R=(kk+sg*eps)*h;m=Mod(N,.5,.5,R);C=np.array([t[3] for t in m.tri]);x,y=C.T
        am=np.where(np.hypot(x-.5,y-.5)<R,3.,1.)
        b=np.stack([am*np.sin(3*x+5*y+.3),am*np.cos(4*x-2*y)*(1+x)],1);g=np.zeros(len(m.flen))
        psi,dt,p,c=m.solve(b,g);S1,S2,loc,p,_=m.read(b,dt,p);z=np.sqrt(m.h**2*0+ (S1*0+1))
        # 上の先端の縦の短い辺: x=.5、y=.5+kk h から
        A=m.key[('n',N//2,N//2+kk)];top=[(e,i) for e,i in m.eid.items() if A in e and m.elen[i]<1.01*eps*h*1.01]
        i=[i for e,i in top][0];l=m.elen[i]
        txt=''
        if sg==1:
            # 恒等式: 小片 K（縦 e・底 b・弧 a）で弧だけ流束 0 の試し
            v=[]
            for k,f in enumerate(m.P):
                es=[m.eid[frozenset((f[j],f[(j+1)%len(f)]))] for j in range(len(f))]
                if i in es and len(f)==3:
                    j=[j for j in range(3) if m.X[f[j]][1]==m.X[A][1] and f[j]!=A]; q=f.index(A)
                    pb=[p[e] for n_,e in enumerate(es) if A in (f[n_],f[(n_+1)%3]) and e!=i][0]
                    v.append((p[i]-pb,m.res[m.off[k]+q],pb,abs(m.elen[es[f.index(A)]])))
            txt=' |p_e-p_b|=|r| の外れ %.1e  p_b %s  l*r %s'%(max(abs(abs(a[0])-abs(a[1])) for a in v)/max(abs(a[1]) for a in v),['%.2e'%a[2] for a in v],['%.3e'%(a[1]*l/np.sqrt(2*R*eps*h)) for a in v])
        print(lab,'R/h',kk,'eps %g'%eps,'p_e %.4e'%p[i],'' if pv is None else '傾き %.3f'%(np.log10(abs(pv/p[i]))),'整合 %.0e'%c,txt,flush=True);pv=p[i]
