from m3 import *
def cr2(a,b): return a[...,0]*b[...,1]-a[...,1]*b[...,0]
V=np.array([1.,.37]);q3,qw=np.polynomial.legendre.leggauss(3);q3=(q3+1)/2;qw=qw/2
def L(t): return np.array([(2*t-1)*(t-1),4*t*(1-t),t*(2*t-1)])
class W:
    def __init__(s,N,kind,rng):
        s.N=N;M=2*N+1;g=np.arange(M)/(2*N)
        if kind=='smooth':
            X,Y=np.meshgrid(g,g,indexing='ij');s.c=np.stack([np.sin(3*X+2*Y),np.cos(2*X-4*Y)*X])
        else: s.c=rng.standard_normal((2,M,M))
        t=(np.arange(20)+.5)/20;H=0;e=1e-5
        P=(np.stack(np.meshgrid(np.arange(20*N),np.arange(20*N),indexing='ij'),-1).reshape(-1,2)+.5)/(20*N)
        s.g=np.zeros((N,N));cl=np.minimum((P*N).astype(int),N-1)
        for d in np.eye(2): np.add.at(s.g,(cl[:,0],cl[:,1]),np.sum((s(P+e*d,cl)-s(P-e*d,cl))**2,1)/(4*e*e)/(20*N)**2)
        s.G=s.g.sum()**.5
    def __call__(s,P,cl=None):
        N=s.N;cl=np.clip((P*N).astype(int),0,N-1) if cl is None else cl;t=P*N-cl;a,b=L(t[:,0]),L(t[:,1]);r=0
        for i in range(3):
            for j in range(3): r=r+a[i]*b[j]*s.c[:,2*cl[:,0]+i,2*cl[:,1]+j]
        return r.T
CAP=True
def field(N,c,R,w):
    """割れた試し v^: セルごとの (三角の頂点, 速度)"""
    h,X,P,arcs,_=mesh(N,c[0],c[1],R);fx=0
    E=defaultdict(list);area=[]
    for k,f in enumerate(P):
        x=X[f];area.append(.5*np.sum(x[:,0]*np.roll(x[:,1],-1)-np.roll(x[:,0],-1)*x[:,1]))
        for i in range(len(f)): E[frozenset((f[i],f[(i+1)%len(f)]))].append((k,i))
    cell=[tuple(np.floor(X[f].mean(0)/h+1e-9).astype(int)) for f in P]
    F=[]
    for k,f in enumerate(P):                      # 外向きの流束、セル k の側の Q2 で
        a=X[f];b=np.roll(a,-1,0);d=b-a;Fl=np.zeros(len(f));cl=np.tile(cell[k],(len(f),1))
        for t,z in zip(q3,qw): v=w(a+t*d,cl);Fl+=z*(v[:,0]*d[:,1]-v[:,1]*d[:,0])
        F.append(Fl)
    S=[]                                          # 小片: 頂点の座標、辺の札、流束、セル
    for k,f in enumerate(P):
        x=X[f];n=len(f);fid=('ft',k);tg=[('arc',frozenset((f[i],f[(i+1)%n]))) if frozenset((f[i],f[(i+1)%n])) in arcs else ('g',) for i in range(n)]
        cc=[cr2(x[i]-x[i-1],x[(i+1)%n]-x[i]) for i in range(n)];i=int(np.argmin(cc))
        ax=[a for a in (0,1) if abs(x[i][1-a]-c[1-a])<1e-12]
        if cc[i]<-1e-15 and ax:                   # 非凸の角 = 極値の点。外向きに足を下ろす
            a=ax[0];sg=np.sign(x[i][a]-c[a]);bst=None
            for j in range(n):
                p,q=x[j],x[(j+1)%n]
                if tg[j][0]=='g' and abs(p[a]-q[a])<1e-14 and sg*(p[a]-x[i][a])>-1e-14 and (p[1-a]-x[i][1-a])*(q[1-a]-x[i][1-a])<0: bst=j
            assert bst is not None
            j=bst;ft=x[i].copy();ft[a]=x[j][a];lam=np.linalg.norm(ft-x[j])/np.linalg.norm(x[(j+1)%n]-x[j])
            def path(s,t):
                r=[s]
                while r[-1]!=t: r.append((r[-1]+1)%n)
                return r
            I1=path(i,j);I2=path((j+1)%n,i);d=x[i]-ft;G=qw@w(ft+q3[:,None]*d,np.tile(cell[k],(3,1)));fl=G[0]*d[1]-G[1]*d[0]   # 足の線の自然な流束（中点）
            S.append([np.vstack([x[I1],ft]),[tg[q] for q in I1[:-1]]+[('h',),fid],np.array([F[k][q] for q in I1[:-1]]+[lam*F[k][j],fl]),cell[k]])
            S.append([np.vstack([x[I2],ft]),[tg[q] for q in I2[:-1]]+[fid,('h',)],np.array([F[k][q] for q in I2[:-1]]+[-fl,(1-lam)*F[k][j]]),cell[k]])
        else: S.append([x,tg,F[k].copy(),cell[k]])
    by=defaultdict(list)
    for k,s in enumerate(S): by[s[3]].append(k)
    fan=defaultdict(list);bad=0
    arx=lambda x:.5*np.sum(x[:,0]*np.roll(x[:,1],-1)-np.roll(x[:,0],-1)*x[:,1]);mx=defaultdict(float)
    for s in S: mx[s[3]]=max(mx[s[3]],arx(s[0]))
    for s in (S if CAP else []):                  # 極値の点の ψ = 足の ψ + 足を通る流束
        ty=[t[0] for t in s[1]];x=s[0];n=len(x)
        if ty.count('arc')!=2 or 'ft' in ty or arx(x)>=mx[s[3]]: continue
        ap=[i for i in range(n) if ty[i-1]=='arc' and ty[i]=='arc'];assert len(ap)==1;ap=ap[0]
        ax=[a for a in (0,1) if abs(x[ap][1-a]-c[1-a])<1e-12];assert ax
        a=ax[0];hit=None
        for j in range(n):
            p,q=x[j],x[(j+1)%n]
            if ty[j]=='g' and abs(p[a]-q[a])<1e-14 and (p[1-a]-x[ap][1-a])*(q[1-a]-x[ap][1-a])<0: hit=j
        if hit is None: continue
        j=hit;ft=x[ap].copy();ft[a]=x[j][a];lam=(ft[1-a]-x[j][1-a])/(x[(j+1)%n][1-a]-x[j][1-a])
        d=x[ap]-ft;G=qw@w(ft+q3[:,None]*d,np.tile(s[3],(3,1)));fl=G[0]*d[1]-G[1]*d[0]   # ψ(ap)-ψ(ft) = 向き ft->ap の流束
        tot=0;i=ap                                 # ap から反時計回りに j まで: ψ(ap)->ψ(x_j)
        # 前の弧 (ap-1,ap)、次の弧 (ap,ap+1)。ap+1 .. j の格子の辺の流束は決まっている
        r=0;i=(ap+1)%n
        while i!=j: r+=s[2][i];i=(i+1)%n
        nxt=-(fl+r+lam*s[2][j]);r2=0;i=(j+1)%n     # ψ(ap+1)-ψ(ap) + r + lam F_j + fl = 0
        while i!=(ap-1)%n: r2+=s[2][i];i=(i+1)%n
        prv=-((1-lam)*s[2][j]+r2-fl)
        s[2][ap]=nxt;s[2][ap-1]=prv
        for i in (ap,(ap-1)%n):
            for q in S:
                if q is not s and s[1][i] in q[1]: q[2][q[1].index(s[1][i])]=-s[2][i]
    ar=lambda x:.5*np.sum(x[:,0]*np.roll(x[:,1],-1)-np.roll(x[:,0],-1)*x[:,1]);ln=lambda x:np.linalg.norm(np.roll(x,-1,0)-x,axis=1)
    for cl,ks in by.items():
        m=max(ks,key=lambda k:ar(S[k][0]));par={m:None};od=[m];lk=[]
        for k in ks:
            for i,t in enumerate(S[k][1]):
                if t[0] in ('arc','ft'):
                    for k2 in ks:
                        if k2!=k and t in S[k2][1]: lk.append((ln(S[k][0])[i],k,i,k2,S[k2][1].index(t)))
        lk.sort(key=lambda z:-z[0])               # 長い弧から先に木を広げる
        while len(od)<len(ks):
            z=next(z for z in lk if z[1] in par and z[3] not in par);par[z[3]]=(z[4],z[1],z[2]);od.append(z[3])
        for k in reversed(od[1:]): i2,kp,i=par[k];r=S[k][2].sum();S[k][2][i2]-=r;S[kp][2][i]+=r
        l=ln(S[m][0])*np.array([t[0] not in('h','ft') for t in S[m][1]]);S[m][2][int(np.argmax(l))]-=S[m][2].sum()
        for k in ks:
            x=S[k][0];n=len(x);psi=np.concatenate([[0],np.cumsum(S[k][2])[:-1]]);c0=x.mean(0);pc=psi.mean()
            for i in range(n):
                j=(i+1)%n;D=np.array([x[j]-x[i],c0-x[i]]);bad+=np.linalg.det(D)<=0
                g=np.linalg.solve(D,[psi[j]-psi[i],pc-psi[i]]);fan[cl].append((x[i],x[j],c0,np.array([g[1],-g[0]])))
    return fan,bad,set(cl for cl,ks in by.items() if len(ks)>1)
def ev(fan,N,Pt,skip=None):
    out=np.zeros_like(Pt);cl=np.clip((Pt*N).astype(int),0,N-1);key=cl[:,0]*N+cl[:,1];o=np.argsort(key,kind='stable');b=np.searchsorted(key[o],np.arange(N*N+1))
    for q in range(N*N):
        I=o[b[q]:b[q+1]]
        if len(I)==0: continue
        T=fan[(q//N,q%N)];A=np.array([t[0] for t in T]);B=np.array([t[1] for t in T]);C=np.array([t[2] for t in T]);vv=np.array([t[3] for t in T]);x=Pt[I][:,None]
        cr=lambda a,b:(b-a)[...,0]*(x-a)[...,1]-(b-a)[...,1]*(x-a)[...,0]
        s=np.minimum(np.minimum(cr(A,B),cr(B,C)),cr(C,A));out[I]=vv[np.argmax(s,1)]
    return out
if __name__=='__main__':
    rng=np.random.default_rng(1)
    w=W(8,'smooth',rng);w.c[0]=1.;w.c[1]=2.;fan,_,_=field(8,(.41,.437),.27,w);print('道具: 一様な場の外れ',max(abs(t[3]-[1,2]).max() for T in fan.values() for t in T))
    a2=sum(.5*abs(cr2(t[1]-t[0],t[2]-t[0])) for T in fan.values() for t in T);print('道具: 面積',a2)
    for kind in ('smooth','rough'):
        pv=None
        for N in (8,12,16,24):
            h=1/N;tau=h*h/2;n=int(round(.1/tau));w=W(N,kind,rng);K=16
            g=(np.arange(K*N)+.5)/(K*N);Q=np.stack(np.meshgrid(g,g,indexing='ij'),-1).reshape(-1,2);cl=(Q*N).astype(int);inn=np.all((Q+V*tau<1),1);Q=Q[inn];cl=cl[inn]
            c=np.array([.4131,.4387]);f0,fx,cut=field(N,c,.25,w);tv=np.zeros(2);C2=0;nf=fx;mx=0
            for s in range(n):
                c=c+V*tau;f1,fx,cut1=field(N,c,.25,w);nf+=fx
                d=np.linalg.norm(ev(f1,N,Q+V*tau)-ev(f0,N,Q),axis=1);S=np.zeros((N,N));np.add.at(S,(cl[:,0],cl[:,1]),d/(K*N)**2)
                m=np.zeros((N,N));
                for z in cut|cut1: m[z]=1
                t=np.sqrt(np.sum(S**2))/h;tv+=[t,np.sqrt(np.sum((S*m)**2))/h];mx=max(mx,t)
                for z,T in f1.items():
                    A=np.array([t[:3] for t in T]).mean(1);C2=max(C2,np.max(np.linalg.norm(np.array([t[3] for t in T])-w(A,np.tile(z,(len(A),1))),axis=1))/w.g[z]**.5)
                f0,cut=f1,cut1
            r=tv/w.G;print(kind,'N',N,'歩',n,'TV %.3f 切れたセル %.3f 1 歩の最大 %.3f C2 %.2f 裏返り %d'%(*r,mx/w.G,C2,nf),'' if pv is None else '傾き(1/h) %.2f %.2f'%tuple(np.log(r/pv[1])/np.log(N/pv[0])),flush=True);pv=(N,r)
