# 扇の中心 = どの辺の線からも一番遠い点（中心の値は頂点の値の、1 次を再現する最小ノルムの重み）
import sys;sys.path.insert(0,'../m3')
import numpy as np
from scipy.optimize import linprog
def cen(Y):
    n=len(Y);D=np.roll(Y,-1,0)-Y;L=np.hypot(*D.T);nn=np.c_[-D[:,1],D[:,0]]/L[:,None];s=np.ptp(Y,0).max()
    sc=np.ptp(Y,0);o=Y.mean(0)  # 薄い小片も読めるように軸ごとに伸ばして解く
    Z=(Y-o)/sc;Dz=np.roll(Z,-1,0)-Z;Lz=np.hypot(*Dz.T);nz=np.c_[-Dz[:,1],Dz[:,0]]/Lz[:,None]
    r=linprog([0,0,-1],A_ub=np.c_[-nz,np.ones(n)],b_ub=-(nz*Z).sum(1),bounds=[(None,None)]*2+[(None,1)])
    if r.status!=0 or r.x[2]<=1e-9: return None
    c=r.x[:2];A=np.vstack([np.ones(n),(Z-c).T]);w=np.linalg.pinv(A) @ np.array([1.,0,0])
    return o+sc*c,w
src=open('../m3/m3.py').read()
def rep(s,a,b,k): assert s.count(a)==k,(a,s.count(a));return s.replace(a,b)
src=rep(src,"c=X[f].mean(0);s.cell","c,wc=cen(X[f]);s.cell",1)
src=rep(src,"g[:,:]+=Gi[:,1:2]/n","g[:,:]+=Gi[:,1:2]*wc",1)
a,b=src.split("for k,f in enumerate(s.P):\n            c=X[f].mean(0)\n");src=a+"for k,f in enumerate(s.P):\n            c=cen(X[f])[0]\n"+b
G={'cen':cen,'__name__':'m3b'};exec(src,G)
import warnings;warnings.filterwarnings('ignore')
p=open('pv.py').read().split("if __name__")[0]
p=rep(p,"from m3 import *","",1)
p=rep(p,"k=int(np.argmin(ar));return","globals()['OUT']=(m,J,vel,ar,w);k=int(np.argmin(ar));return",1)
# 落とした試し: 面積 <= thr*h^2 の小片の線の跳びに h^2 の重みの罰
p=rep(p,"def proj(N,cx,cy,R,con,rho=(1.,1.),out=False):","def proj(N,cx,cy,R,con,rho=(1.,1.),cut=0):",1)
p=rep(p,"M=w[:,None]*V;s=np.linalg.norm(M,axis=0);M=M/s;rh=w*z","""M=w[:,None]*V;s=np.linalg.norm(M,axis=0);M=M/s;rh=w*z
    if cut:
        a0=np.zeros(len(m.P))
        for k,i,A,c,v in m.tri: a0[k]+=A
        bad=a0<=cut*h*h;S=[]
        for r,t in enumerate(m.ft):
            if t[0]=='e' and (t[1] in m.arcs or len(m.Es[t[1]])==1): continue
            if any(bad[k] for k in ([t[1]] if t[0]=='f' else [q[0] for q in m.Es[t[1]]])): S.append(r)
        if S: BB=(m.B @ m.J).tocsr()[S].toarray()[:,fr];M=np.vstack([M,h*np.sqrt(m.flen[S])[:,None]*BB/s]);rh=np.r_[rh,np.zeros(len(S))]""",1)
G.update(sys=sys,np=np);exec(p,G);proj=G['proj']
if __name__=='__main__':
    # 道具の行: 1 次の速度の再現（剛体の回転の ψ でなく一様流）
    m=G['Mod'](8,.4931,.5127,.2513);ps=m.X @ np.array([1.,2.]);v=max(abs(np.array([vv @ ps[m.P[k]] for k,i,A,c,vv in m.tri])-np.array([2.,-1.])).ravel());print('道具 一様流の外れ %.1e 面積の和-1 %.1e 最小の扇 %.1e'%(v,sum(t[2] for t in m.tri)-1,min(t[2] for t in m.tri)))
    if '--tools' in sys.argv: sys.exit()
    rng=np.random.default_rng(4)
    for N in (8,16):
        o=[];n=0
        while len(o)<60 and n<600:
            n+=1;c=.45+.1*rng.random(2);R=.2+.1*rng.random();g=[(x*N)%1 for x in (c[0]+R,c[0]-R,c[1]+R,c[1]-R)]
            if min(min(x,1-x) for x in g)<.02: continue
            try: q=proj(N,*c,R,1)
            except TypeError: q=None  # 星形の中心が無い
            if q: m,J,vel,ar,w=G['OUT'];o.append((q[1]/R,min(min(x,1-x) for x in g),max(np.hypot(*vel.T)),min(ar)*N*N))
        o=np.array(o);i=np.argsort(-o[:,0]);print('C1 N',N,len(o),'/',n,'H/R 中央値 %.2f 最大 %.2f 比 %.2f'%(np.median(o[:,0]),o[:,0].max(),o[:,0].max()/np.median(o[:,0])));print('  上の 5 つ (H/R, 先端の隙間/h, 最大の速さ, 最小の小片)',[' '.join('%.2g'%x for x in r) for r in o[i[:5]]],flush=True)
    pre=None
    for N in (8,16,32):
        E=(1e-1,1e-2,1e-3,1e-4,1e-5);T={0:[],1:[],2:[]}
        for e in E:
            for con in (0,1): q=proj(N,.5,.5,.25+e/N,con);T[con].append(q);u=G['OUT']
            q=proj(N,.5,.5,.25+e/N,1,cut=1/N);v=G['OUT'];T[2].append(q+(np.linalg.norm(u[4]*(u[2]-v[2]).ravel())*N,))
        sl=lambda y:['%.2f'%-np.log10(b/a) for a,b in zip(y,y[1:])]
        print('C2 N',N,'拘束なし φ',['%.3g'%q[0] for q in T[0]],'傾き',sl([1/q[0] for q in T[0]]),'H',['%.2f'%q[1] for q in T[0]])
        print('   M_T φ',['%.3g'%q[0] for q in T[1]],'H',['%.2f'%q[1] for q in T[1]])
        x=[q[-1] for q in T[2]];print('C3 N',N,'落とした試し H',['%.2f'%q[1] for q in T[2]],'‖Pz-v‖/h',['%.2f'%y for y in x],'拘束の残り %.0e'%max(q[3] for q in T[2]),flush=True)
