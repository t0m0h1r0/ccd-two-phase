import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','pk'))
from t import *; import c as C, t, time, json
from cb import Bext as B; t.B=B; C.t.B=B
gl=np.polynomial.legendre.leggauss
g4,w4=gl(4);g4=(g4+1)/2;w4=w4/2; g16,w16=gl(16);g16=(g16+1)/2;w16=w16/2
gx=np.repeat(g6,6);gy=np.tile(g6,6);gw=np.repeat(w6,6)*np.tile(w6,6)
def flat(d): return np.stack([d[:,e+1:].sum(1) for e in range(5)],1)   # B_{e+1/2}=sum_{j>e} phi'_j
def mono(x,y,c0): X,Y=x-c0[0],y-c0[1]; return np.stack([1+0*X,X,Y,X*X,X*Y,Y*Y],1)
# edges: (0,a,b)=(a,b)->(a,b+1) (u), (1,a,b)=(a,b)->(a+1,b) (v = -)
ends=lambda e:((e[1],e[2]),(e[1],e[2]+1)) if e[0]==0 else ((e[1],e[2]),(e[1]+1,e[2]))
class XT:
    def __init__(s,sp,grow=0): s.s=sp;s.g0=grow;s.c={};s.res=0.;s.f={};s.mx=0
    def free(s,e):   # K_full: own support (5x6 cells) holds a full cell
        if e not in s.f: o,a,b=e; s.f[e]=any(s.s.full(a+i,b+j) for i in (range(-3,3) if o==0 else range(-2,3)) for j in (range(-2,3) if o==0 else range(-3,3)))
        return s.f[e]
    def tie(s,e):
        if e in s.c: return s.c[e]
        for g in range(s.g0,s.g0+6):
            x,res=s.tie1(e,g)
            if res<1e-9: break
        s.mx=max(s.mx,g-s.g0); s.res=max(s.res,res); s.c[e]=x; return x
    def tie1(s,e,g_):
        bd={}
        for p,sg in zip(ends(e),(-1.,1.)):
            for q,c in ([(p,1.)] if s.s.inner(p) else s.s.tie(p)): bd[q]=bd.get(q,0.)+sg*c
        ks=list(bd); a0,a1=min(q[0] for q in ks)-g_,max(q[0] for q in ks)+g_; b0,b1=min(q[1] for q in ks)-g_,max(q[1] for q in ks)+g_
        nd=[(a,b) for a in range(a0,a1+1) for b in range(b0,b1+1) if s.s.inner((a,b))]; ni={q:i for i,q in enumerate(nd)}
        E=[(o,a,b) for o in (0,1) for a,b in nd if ends((o,a,b))[1] in ni and s.free((o,a,b))]
        M=np.zeros((len(nd)+60,len(E))); rhs=np.zeros(len(nd)+60)
        for q,c in bd.items(): rhs[ni[q]]=c
        ca,cb=(a0+a1)/2,(b0+b1)/2; L=max(a1-a0,b1-b0)/2; ch=lambda x,n: np.polynomial.chebyshev.chebval(x/L,[0]*n+[1])
        P=[(o,i,j) for o in (0,1) for i in range(6 if o==0 else 5) for j in range(5 if o==0 else 6)]
        for m,(o,a,b) in enumerate(E): p,q=ends((o,a,b)); M[ni[p],m]=-1; M[ni[q],m]=1
        for r,(o,i,j) in enumerate(P):
            for m,(o2,a,b) in enumerate(E):
                if o==o2: M[len(nd)+r,m]=ch(a+(.5 if o else 0)-ca,i)*ch(b+(0 if o else .5)-cb,j)
            if o==e[0]: rhs[len(nd)+r]=ch(e[1]+(.5 if o else 0)-ca,i)*ch(e[2]+(0 if o else .5)-cb,j)
        x=np.linalg.lstsq(M,rhs,rcond=1e-11)[0]; return [(E[m],x[m]) for m in range(len(E)) if abs(x[m])>1e-14],np.abs(M@x-rhs).max()/max(1,np.abs(rhs).max())
def gen(N,G,L=None):
    e_,q_=np.linalg.eigh(G); kp=e_>e_[-1]*1e-12; X=q_[:,kp]/np.sqrt(e_[kp]); nl=q_[:,~kp]
    lk=np.linalg.norm(N@nl)/max(np.linalg.norm(N),1e-300) if nl.shape[1] else 0.
    m1=max(0.,np.linalg.eigvalsh(X.T@N@X)[-1]); m2=0.
    if L is not None:
        m2=np.linalg.norm(L@X,2); lk=max(lk,np.linalg.norm(L@nl)/max(np.linalg.norm(L),1e-300)) if nl.shape[1] else lk
    return m1,m2,lk
CUT=1e-10
def gens(N,A,L):   # same sup, from the SVD of the rows (||A v|| = ||r_K||): no squaring
    _,S,V=np.linalg.svd(np.linalg.qr(A)[1]); kp=S>S[0]*CUT; X=V[kp].T/S[kp]; nl=V[~kp].T
    lk=max(np.linalg.norm(N@nl)/np.linalg.norm(N),np.linalg.norm(L@nl)/np.linalg.norm(L)) if nl.shape[1] else 0.
    gens.gap=(S[kp][-1]/S[0],(S[~kp][0]/S[0] if (~kp).any() else 0.))
    return max(0.,np.linalg.eigvalsh(X.T@N@X)[-1]),np.linalg.norm(L@X,2),lk
def run(ph,ctr,W,dl,grow=0,oldP=False):
    s=Sp(ph); xt=XT(s,grow); D=max(dl); LL=W+12; c0=ctr
    nodes=[j for j in ((ctr[0]+a,ctr[1]+b) for a in range(-W,W+1) for b in range(-W,W+1)) if s.inner(j)]; ni={j:n for n,j in enumerate(nodes)}
    ed=sorted({e for (a,b) in nodes for e in ((0,a,b),(0,a,b-1),(1,a,b),(1,a-1,b)) if xt.free(e)}); ei={e:n for n,e in enumerate(ed)}; n=len(ed)
    d=np.zeros((n,len(nodes)))
    for e,m in ei.items():
        for p,sg in zip(ends(e),(-1.,1.)):
            if p in ni: d[m,ni[p]]+=sg
    T={}; t2=[0.]
    def TC(c):
        if c not in T:
            M=np.zeros((60,n)); M0=np.zeros((36,len(nodes))); loc=[(0,c[0]+a-2,c[1]+b-2) for a in range(6) for b in range(5)]+[(1,c[0]+a-2,c[1]+b-2) for a in range(5) for b in range(6)]
            for m,e in enumerate(loc):
                for q,w in ([(e,1.)] if xt.free(e) else xt.tie(e)):
                    if q in ei: M[m,ei[q]]+=w
            for m,(a,b) in enumerate(itertools.product(range(6),range(6))):
                j=(c[0]+a-2,c[1]+b-2)
                for q,w in ([(j,1.)] if s.inner(j) else s.tie(j)):
                    if q in ni: M0[m,ni[q]]+=w
            dl_=np.zeros((60,36))
            for m,e in enumerate(loc):
                for p,sg in zip(ends(e),(-1.,1.)): dl_[m,(p[0]-c[0]+2)*6+p[1]-c[1]+2]=sg
            R=dl_@M0; t2[0]=max(t2[0],np.abs(M@d-R).max()/max(1.,np.abs(M).max(),np.abs(R).max())); T[c]=M
        return T[c]
    def rows(c,x,y):
        a,da=B(x-c[0]);b,db=B(y-c[1]);fa,fb=flat(da),flat(db); m=len(x); M=TC(c)
        return (a[:,:,None]*fb[:,None,:]).reshape(m,30)@M[:30], -(fa[:,:,None]*b[:,None,:]).reshape(m,30)@M[30:]
    Gc={};Rw={}
    def cell(c):
        if c not in Gc:
            x,y=c[0]+gx,c[1]+gy; u,v=rows(c,x,y); p=mono(x,y,c0); sw=np.sqrt(gw)[:,None]; Rw[c]=(u*sw,v*sw,p*sw); Gc[c]=((u.T*gw)@u+(v.T*gw)@v,np.stack([(p.T*gw)@u,(p.T*gw)@v]),(p.T*gw)@p)
        return Gc[c]
    cc=(ph.c[0]+dl[0],ph.c[1]+dl[1])
    def chord(fix,ax,lo,hi):
        q=ph.r**2-(fix-cc[ax])**2; o=cc[1-ax]
        if ph.inn: return [] if q<=0 else [(max(lo,o-q**.5),min(hi,o+q**.5))]
        return [(lo,hi)] if q<=0 else [(lo,min(hi,o-q**.5)),(max(lo,o+q**.5),hi)]
    def wt(c):
        if not ph.inn: return min(1.,2*max(0.,np.hypot(max(c[0]-ph.c[0],ph.c[0]-c[0]-1,0),max(c[1]-ph.c[1],ph.c[1]-c[1]-1,0))-ph.r))  # 2 dist(cell, circle), inner phase
        return min(1.,max(0.,2*(ph.r-np.hypot(max(abs(c[0]-ph.c[0]),abs(c[0]+1-ph.c[0])),max(abs(c[1]-ph.c[1]),abs(c[1]+1-ph.c[1]))))))
    Den=np.zeros((n,n));Num=np.zeros((n,n));out=[];gap=[];pw={};pw0={}
    for K in [(ctr[0]+a,ctr[1]+b) for a in range(-LL,LL+1) for b in range(-LL,LL+1)]:
        if not ph.meets(*K): continue
        i,k=K; rd=set()
        for a in range(6):
            for b in range(6):
                j=(i+a-2,k+b-2); rd|={j} if s.inner(j) else {q for q,_ in s.tie(j)}
        if not oldP:
            rd=set()
            rc=[(i,k)]+([(i+1,k)] if dl[0]>0 else [])+([(i,k+1)] if dl[1]>0 else [])   # the new piece is read in K and in the old cells its strips lie in
            for e in [(0,x_+a-2,y_+b-2) for x_,y_ in rc if ph.meets(x_,y_) for a in range(6) for b in range(5)]+[(1,x_+a-2,y_+b-2) for x_,y_ in rc if ph.meets(x_,y_) for a in range(5) for b in range(6)]:
                for q,_ in ([(e,1.)] if xt.free(e) else xt.tie(e)): rd|=set(ends(q))
        P={(j[0]+a,j[1]+b) for j in rd for a in range(-3,3) for b in range(-3,3) if s.full(j[0]+a,j[1]+b)}
        if not any(abs(a-ctr[0])<=W+3 and abs(b-ctr[1])<=W+3 for a,b in P): continue
        G=np.zeros((n,n));M=np.zeros((2,6,n));H=np.zeros((6,6));Hw=np.zeros((6,6))
        for c in P: a,b,h=cell(c); G+=a;M+=b;H+=h;Hw+=wt(c)*h
        Z=[np.linalg.solve(H,M[q]) for q in (0,1)]; GK=G-M[0].T@Z[0]-M[1].T@Z[1]; GK=(GK+GK.T)/2; Den+=GK
        reg=[]
        if dl[0]>0:
            for g,w in zip(g4,w4):
                x=i+1+dl[0]*g
                for lo,hi in chord(x,0,k+dl[1],k+1.):
                    if hi>lo: reg.append(((i+1,k),x+0*g16,lo+(hi-lo)*g16,dl[0]*w*(hi-lo)*w16))
        if dl[1]>0:
            for g,w in zip(g4,w4):
                y=k+1+dl[1]*g
                for lo,hi in chord(y,1,i+dl[0],i+1.):
                    if hi>lo: reg.append(((i,k+1),lo+(hi-lo)*g16,y+0*g16,dl[1]*w*(hi-lo)*w16))
        NK=np.zeros((n,n));LK=np.zeros((2,6,n))
        for nb,x,y,w in reg:
            p=mono(x,y,c0); a=rows(nb,x,y); b=rows(K,x,y)
            for q in (0,1):
                df=a[q]-b[q]; sm=a[q]+b[q]-2*p@Z[q]; F=(df.T*w)@sm; NK+=(F+F.T)/2; LK[q]+=(p.T*w)@df
        Num+=NK
        if not np.abs(NK).max()>0: continue
        ch=np.linalg.inv(np.linalg.cholesky(Hw)); Lq=np.vstack([ch@LK[0],ch@LK[1]])
        D3=D**3; Ps=sorted(P); q_=np.linalg.qr(np.vstack([Rw[c][2] for c in Ps]))[0]; A_=[np.vstack([Rw[c][q] for c in Ps]) for q in (0,1)]; A_=np.vstack([a-q_@(q_.T@a) for a in A_])
        m1,m2,lk=gens(NK,A_,Lq); gap.append(gens.gap); z1,z2,_=gens(d.T@NK@d,A_@d,Lq@d) if np.abs(NK@d).max()>0 else (0,0,0)
        out.append((K,m1/D3,m2/D3,z1/D3,z2/D3,lk))
        for c in P: pw[c]=pw.get(c,0)+max(m1,m2)/D3; pw0[c]=pw0.get(c,0)+max(z1,z2)/D3
    gX=gen(Num,Den)[0]/D**3; g0=gen(d.T@Num@d,d.T@Den@d)[0]/D**3
    A=np.array([o[1:] for o in out]); h=A[:,:2].max(1).argmax()
    bad=sum(1 for e in {(o,ctr[0]+a,ctr[1]+b) for o in (0,1) for a in range(-W-3,W+4) for b in range(-W-3,W+4)} if s.inner(ends(e)[0]) and s.inner(ends(e)[1]) and not xt.free(e))
    tool=dict(n=n,npsi=len(nodes),K=len(out),T2=t2[0],T3=xt.res,T4=A[:,4].max(),kept=min(g[0] for g in gap),dropped=max(g[1] for g in gap),boxgrow=xt.mx,T5_bad_edges=bad)
    val=dict(div=dict(glob=g0,K=A[:,2].max(),S=A[:,2:4].max(1).sum(),mu2=A[:,3].max(),point=max(pw0.values())),X=dict(glob=gX,K=A[:,0].max(),S=A[:,:2].max(1).sum(),mu2=A[:,1].max(),point=max(pw.values()),worst=out[h][0]))
    return tool,val
def cases(r):
    top=r; sg=lambda m:r-(r*r-m*m/4)**.5; q=int(np.floor(.31-r*.5**.5)); q2=int(np.floor(.17-r*.5**.5))
    return [('45 normal adv',Ph((.31,.17),r,False),(q,q2),(.002,.002)),('vertex 3 cut tangential',Ph((.5,top+sg(3)-1e-3-r),r,False),(0,int(r)),(.002,0)),('vertex 5 cut (chord 4) tangential',Ph((.5,top+sg(4)-r),r,False),(0,int(r)),(.002,0))]
if __name__=='__main__':
    t0=time.time(); W=int(sys.argv[1]); grow=int(sys.argv[2]); tag=sys.argv[3]
    f=lambda d:' '.join('%s=%s'%(k,('%.1e'%v if isinstance(v,float) else v)) for k,v in d.items())
    if tag=='T1':
        r=20.; sg=lambda m:r-(r*r-m*m/4)**.5
        _,v=run(Ph((.5,20+sg(3)-1e-3-r),r,False),(0,20),W,(0,.002),0,True); print('T1a glob %.4g (7.38) K %.4g (371)'%(v['div']['glob'],v['div']['K']))
        tl,v=run(Ph((.31,.17),r,True),(14,14),W,(.002,.002)); print('T1b S %.4g (8.97e4)'%v['X']['S'],f(tl)); print('%.0fs'%(time.time()-t0)); sys.exit()
    V={}
    for r in (20.,6.):
        for nm,ph,ct,dl in cases(r): tl,v=run(ph,ct,W,dl,grow); V['r=%g %s'%(r,nm)]=v; print('r=%g %s | %s | %.0fs'%(r,nm,f(tl),time.time()-t0),flush=True)
    json.dump(V,open('val_%s.json'%tag,'w'),indent=1,default=float)
