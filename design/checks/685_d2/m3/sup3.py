from m3 import *
from scipy.linalg import svd,qr
def sup(cf):
    m=Mod(*cf)
    if min(t[2] for t in m.tri)<=0: return None
    h=m.h;nt=len(m.tri);nf=len(m.flen);psi,dt,p,c=m.solve(np.zeros((nt,2)),np.zeros(nf)) # C を作る
    M=np.zeros((m.nb,2*nt+nf))
    for t,(k,i,A,cc,v) in enumerate(m.tri): M[m.off[k]:m.off[k]+v.shape[1],2*t:2*t+2]=np.sqrt(A)*v.T
    M[:,2*nt:]=(m.B.T @ sp.diags(np.sqrt(m.flen/h))).toarray()
    fr=np.setdiff1d(np.arange(len(m.X)),m.bd);G=(m.J.T @ M)[fr]
    G=G/np.linalg.norm(G,axis=1)[:,None]
    Q,_=qr(G.T,mode='economic')                   # 拘束の行の空間
    C=m.C.toarray();ne=len(m.E)
    # 割れた試しの行を大きさで割って解く: C p = -M x
    pin=np.linalg.pinv(C,rcond=1e-10)
    I=M-(M @ Q) @ Q.T;Pm=-pin @ I;cons=np.abs(C @ Pm+I).max()/np.abs(I).max()
    area=np.zeros(len(m.P))
    for (k,i,A,*_) in m.tri: area[k]+=A
    main={}
    for k,cl in enumerate(m.cell):
        if cl not in main or area[k]>area[main[cl]]: main[cl]=k
    est=[max((m.eid[frozenset((f[i],f[(i+1)%len(f)]))] for i in range(len(f))),key=lambda e:m.elen[e]) for f in m.P]
    idx=[est[main[cl]] for cl in main];Pm=Pm-Pm[idx].mean(0)
    s=lambda A:np.linalg.norm(A,2)
    F=m.elen[:,None]*Pm;x=np.linalg.svd(F,full_matrices=False)[2][0];b=x[:2*nt].reshape(nt,2)/np.sqrt([t[2] for t in m.tri])[:,None];g=x[2*nt:]/np.sqrt(h*m.flen);psi,dt,p,c=m.solve(b,g);r=m.read(b,dt,p)
    return s(h*Pm[idx])**2,s(F)**2,s(Pm),cons,abs(r[1]/s(F)**2-1)
if __name__=='__main__':
    print('一様格子に近い基準（R=.27、一般の中心）',sup((8,.51,.487,.27)))
    for eps in (1e-1,1e-2,1e-3,1e-4,1e-5):
        r=[]
        for sg in (1,-1):
            for (cx,cy) in ((.5131,.4873),(.4711,.5307)):
                nd=np.array([round((cx+.19)*8)/8,round((cy+.19)*8)/8]);r.append(sup((8,cx,cy,np.hypot(nd[0]-cx,nd[1]-cy)+sg*eps/8)))
        t=[sup((8,.5,.5,k/8+sg*eps/8)) for k in (2,3) for sg in (1,-1)]
        for lab,q in (('節点',r),('先端',t)):
            g=[z for z in q if z];print(lab,'eps %g'%eps,'置き方 %d（除いた %d）'%(len(g),len(q)-len(g)),'sup S1 %.3f sup S2 %.3f sup|p| %.2e 整合 %.0e 直に解いた値との相対の差 %.0e'%tuple(np.max(g,0)),flush=True)
    rng=np.random.default_rng(5);g=[sup((8,.5+.1*rng.random(),.5+.1*rng.random(),.2+.1*rng.random())) for _ in range(40)];q=[z for z in g if z]
    print('乱数の中心',len(q),'除いた',len(g)-len(q),'sup S1 %.3f S2 %.3f p %.2e 整合 %.0e 差 %.0e'%tuple(np.max(q,0)))
    for N in (6,8,12): print('N',N,sup((N,.51,.487,.27)))
