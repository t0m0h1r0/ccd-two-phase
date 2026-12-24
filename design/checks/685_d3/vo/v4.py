# Theta rows on the current sheet (A4 C^3 two lines, C5-C10, D4 with the actual points). geometry (ties, block SVD) once per placement; rules of cells beyond the reach of Theta are shared by the 8 line positions and the twin
import sys,time,json,os,pickle; A_=sys.argv[1:]
from v2 import *; import th,tile4
W_=4; REC=('mu','s','C2','eps')
class Geo:
    def __init__(g,nm):
        g.nm=nm; _,ph,ct,_=[p for p in PL if p[0]==nm][0]; g.ph,g.ct=ph,ct; s=g.s=Sp(ph); xt=g.xt=XT(s,0); W=W_; LL=W+12
        nodes=[j for j in ((ct[0]+a,ct[1]+b) for a in range(-W,W+1) for b in range(-W,W+1)) if s.inner(j)]; ed=sorted({e for (a,b) in nodes for e in ((0,a,b),(0,a,b-1),(1,a,b),(1,a-1,b)) if xt.free(e)}); ei={e:n for n,e in enumerate(ed)}; g.n=len(ed)
        loc=lambda q:[(0,q[0]+a-2,q[1]+b-2) for a in range(6) for b in range(5)]+[(1,q[0]+a-2,q[1]+b-2) for a in range(5) for b in range(6)]; g.T={}
        def TC(q0):
            if q0 not in g.T:
                M=np.zeros((60,g.n))
                for m,e in enumerate(loc(q0)):
                    for q,w in ([(e,1.)] if xt.free(e) else xt.tie(e)):
                        if q in ei: M[m,ei[q]]+=w
                g.T[q0]=M
            return g.T[q0]
        g1,w1=gl(6); g1=(g1+1)/2; w1=w1/2; hx=np.repeat(g1,6);hy=np.tile(g1,6);hw=np.repeat(w1,6)*np.tile(w1,6); sq=np.sqrt(hw)[:,None]; Cc={}
        def full(q0):
            if q0 not in Cc: x,y=q0[0]+hx,q0[1]+hy; u,v=g.basis(q0,x,y); M=TC(q0); Cc[q0]=(x,y,u@M[:30]*sq,v@M[30:]*sq)
            return Cc[q0]
        g.K=[]; g.drop=[0,1.,0.]
        for K in [(ct[0]+a,ct[1]+b) for a in range(-LL,LL+1) for b in range(-LL,LL+1)]:
            if not ph.meets(*K): continue
            rd=set()
            for e in loc(K):
                for q,_ in ([(e,1.)] if xt.free(e) else xt.tie(e)): rd|=set(ends(q))
            P=sorted({(j[0]+a,j[1]+b) for j in rd for a in range(-3,3) for b in range(-3,3) if s.full(j[0]+a,j[1]+b)})
            if not any(abs(a-ct[0])<=W+3 and abs(b-ct[1])<=W+3 for a,b in P): continue
            F=[full(q) for q in P]
            if np.abs(TC(K)).max()==0: continue
            assert max(np.abs(f_[2+q]).max() for f_ in F for q in (0,1))>0
            mp=[mono(f_[0],f_[1],ct)*sq for f_ in F]; Q,_=np.linalg.qr(np.vstack(mp)); A=np.vstack([a-Q@(Q.T@a) for a in [np.vstack([f_[2+q] for f_ in F]) for q in (0,1)]]); _,S,V=np.linalg.svd(np.linalg.qr(A)[1]); kp=S>S[0]*1e-10
            g.drop=[max(g.drop[0],int((~kp).sum())),min(g.drop[1],float(S[kp][-1]/S[0])),max(g.drop[2],float(S[~kp][0]/S[0]) if (~kp).any() else 0.)]; band=not all(s.full(K[0]+a,K[1]+b) for a in (-1,0,1) for b in (-1,0,1)); g.K.append((K,P,V[kp].T/S[kp],band))
        g.cells=sorted({q for k in g.K for q in k[1]}|{k[0] for k in g.K}); top=ph.c[1]+ph.r; vert=abs(ph.c[0]-.5)<1e-9; g.vt={k[0]:k[3] and vert and abs(k[0][0]+.5-ph.c[0])<=3.5 and k[0][1]+1.5>top-1.5 for k in g.K}
    @staticmethod
    def basis(q0,x,y):
        a,da=B(x-q0[0]);b,db=B(y-q0[1]);fa,fb=flat(da),flat(db); m=len(x); return (a[:,:,None]*fb[:,None,:]).reshape(m,30),-(fa[:,:,None]*b[:,None,:]).reshape(m,30)
def dist(ph,K): return abs(np.hypot(K[0]+.5-ph.c[0],K[1]+.5-ph.c[1])-ph.r)
def rule_pair(ph,K,v,D,N,TH):
    sw=abs(K[0]+.5-ph.c[0])>abs(K[1]+.5-ph.c[1]); p=swap(ph) if sw else ph; k=(K[1],K[0]) if sw else K; vv=v.swap() if sw else v; band=not all(ph.full(K[0]+a,K[1]+b_) for a in (-1,0,1) for b_ in (-1,0,1)); r=[]
    for sd in ('new','old'):
        psi,T=TH[sw,sd]; q=tile4.Tile(p,k,D,vv,sd,band,psi,T).rule(N); r.append(None if q is None else ((q[1],q[0],q[2]) if sw else q))
    return r
def lines(g,N,D,sg,j):   # both lines at height (j+.5)/8 above the cell bottom in source coordinates at the middle column
    ph=g.ph; s=1. if ph.c[1]<g.ct[1] else -1.; top=ph.c[1]+s*ph.r; f_=((j+.5)/8+D/2*sg[1])%1.; W=((top-f_)%1. if ph.inn else (f_-top)%1.); W=W+(2. if W<.6 else 1.); return W-1.,W
def thetas(g,N,D,v,a0W):
    o={}
    for sw in (False,True):
        p=swap(g.ph) if sw else g.ph; vv=v.swap() if sw else v
        for sd in ('new','old'):
            psi,T,_,_=th.make(p,vv,D,*(a0W or (1.,2.)),sd); o[sw,sd]=(psi,T if a0W else None)
    return o
def run(g,N,sg,j,cache,cf=1.):   # j: line position 0..7, or None = twin (no Theta)
    k=2*np.pi/N; D=1.8/N; ph,ct=g.ph,g.ct; v=tile.Vel(sg[0],sg[1],k,ct[0]+.5,ct[1]+.75,k*k*24/N*cf,None); aw=None if j is None else lines(g,N,D,sg,j); TH=thetas(g,N,D,v,aw); tile4.reset(); R={}; t1=0.; gate={}
    if aw: gate=dict(a0=aw[0],W=aw[1],gap=max(T.gap for _,T in TH.values()),rate=max(float(np.abs(T.vel(*np.random.default_rng(0).uniform(-1,1,(2,4000))*0+np.stack([T.c1.C[0]+(T.c1.R+np.linspace(-aw[1],aw[1],4000))*np.cos(np.linspace(-np.pi,np.pi,4000)*.999),T.c1.C[1]+(T.c1.R+np.linspace(-aw[1],aw[1],4000))*np.sin(np.linspace(-np.pi,np.pi,4000)*.999)]),True)[1]).sum(-1).max())/2 for _,T in TH.values()))
    win={q[0] for q in g.K}
    for q in g.cells:
        near=aw is not None and dist(ph,q)<=aw[1]+.75 and q in win; key=(N,q)
        if near: r=rule_pair(ph,q,v,D,N,TH)
        else:
            if key not in cache: cache[key]=rule_pair(ph,q,v,D,N,TH if aw is None else {a:(b[0],None) for a,b in TH.items()})
            r=cache[key]
        R[q]=r
        if r[0] is not None and r[1] is not None: ref=ph.pts(*q,0.)[2].sum() if not ph.full(*q) else 1.; t1=max(t1,abs(r[0][2].sum()-ref),abs(r[1][2].sum()-ref))
    AG={}
    def act(q):
        if q not in AG: r=R[q][1]; u,w=g.basis(q,r[0],r[1]); M=g.T[q]; m=mono(r[0],r[1],ct); AG[q]=((m.T*r[2])@m,((m.T*r[2])@u)@M[:30],((m.T*r[2])@w)@M[30:])
        return AG[q]
    out={}; pw={}; p0={}
    for K,P,X,band in g.K:
        ra,rb=R[K]
        if ra is None or rb is None: continue
        wa,wb=ra[2],rb[2]*(ra[2].sum()/rb[2].sum()); ag=[act(q) for q in P]; Lw=np.linalg.inv(np.linalg.cholesky(sum(a[0] for a in ag))); Zw=[Lw@sum(a[1+q] for a in ag) for q in (0,1)]
        def vals(r_): u,w=g.basis(K,r_[0],r_[1]); M=g.T[K]; q=mono(r_[0],r_[1],ct)@Lw.T; return q,[u@(M[:30]@X)-q@(Zw[0]@X),w@(M[30:]@X)-q@(Zw[1]@X)]
        qa,Ra=vals(ra); qb,Rb=vals(rb); G=sum((r_.T*wa)@r_ for r_ in Ra); m1=max(0.,-np.linalg.eigvalsh((lambda Z:(Z+Z.T)/2)(G-sum((r_.T*wb)@r_ for r_ in Rb)))[0])
        m2=np.linalg.norm(np.vstack([(qa.T*wa)@r_ for r_ in Ra])-np.vstack([(qb.T*wb)@r_ for r_ in Rb]),2); sK=np.linalg.norm(((qa.T*wa)@qa-(qb.T*wb)@qb)[:,1:]); mu=max(m1,m2)
        out[K]=(mu,sK,float(np.linalg.eigvalsh(G)[-1]),epK(ra,rb,K),band,g.vt[K],aw is not None and dist(ph,K)<=aw[1]+.71)
        for q in P: pw[q]=pw.get(q,0.)+2*mu; p0[q]=p0.get(q,0.)+2*sK
    st=dict(tile4.STAT); return dict(theta=max(pw.values()),theta0=max(p0.values()),K={str(k_):[float(z) for z in x] for k_,x in out.items()}),dict(T1=t1,**gate,**{k_:(float(z) if isinstance(z,(float,np.floating)) else int(z)) for k_,z in st.items()})
def show(key,va,tl,t): print(key,'| T1 %.1e'%tl['T1'],' '.join('%s=%s'%(k_,('%.2g'%z if isinstance(z,float) else z)) for k_,z in tl.items() if k_!='T1'),'| %.0fs'%t,flush=True)
if __name__=='__main__':
    fn='val4.json'; V=json.load(open(fn)) if os.path.exists(fn) else {}; PK=pick(); GE={}
    if A_[1]=='real':   # separation row fixed before the values: worst line position at N=24, fold / 7 (gap of the size seen in the real run)
        for pi in [int(z) for z in A_[0].split(',')]:
            nm,sg=PK[pi]; j=max(range(8),key=lambda j:V['N=24 %s j=%d'%(nm,j)]['theta']); t=time.time(); va,tl=run(Geo(nm),24,sg,j,{},1/7); V['real N=24 %s j=%d'%(nm,j)]=dict(va,tool=tl); show('real %s j=%d'%(nm,j),va,tl,time.time()-t); json.dump(V,open(fn,'w'),default=str)
        sys.exit()
    for N in [int(z) for z in A_[1].split(',')]:
        for pi in [int(z) for z in A_[0].split(',')]:
            nm,sg=PK[pi]; cache={}
            for j in [None]+list(range(8)):
                key='N=%d %s j=%s'%(N,nm,j)
                if key in V: continue
                t=time.time()
                if nm not in GE: GE[nm]=Geo(nm); print('geo',nm,len(GE[nm].K),'K',len(GE[nm].cells),'cells n',GE[nm].n,'drop',GE[nm].drop,'tie res %.1e'%GE[nm].xt.res,'%.0fs'%(time.time()-t),flush=True)
                va,tl=run(GE[nm],N,sg,j,cache); V[key]=dict(va,tool=tl); show(key,va,tl,time.time()-t); json.dump(V,open(fn+'.t','w'),default=str); os.replace(fn+'.t',fn)
