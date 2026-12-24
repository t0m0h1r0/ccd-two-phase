# mu_K, s_K, C2, eps' for single old pieces K: rule nodes/moments in mp (DPS digits), ties/Gram/projection exact rationals (flint), last step (sym. eig of a well scaled matrix) double
import sys,os,itertools,json,time; from fractions import Fraction as Fr
import mpmath as mp, flint, numpy as np
sys.path.insert(0,'../old'); 
import o3
from o3 import Sp,XT,ends,places,LG
Q=flint.fmpq
def q(x): 
    f=Fr(x) if not isinstance(x,Fr) else x; return Q(f.numerator,f.denominator)
def M_(r,c): return flint.fmpq_mat(r,c)
# B-spline pieces: phi_a on the unit cell, coefficients of t^p (exact)
from math import comb
def pieces():
    P=[]
    for a in range(6):
        c=[Fr(0)]*6
        for k in range(7):
            s=Fr(-(a-2)+3-k)      # (t+s)_+^5 on t in (0,1): active iff s>=0
            if s>=0:
                for p in range(6): c[p]+=Fr((-1)**k*comb(6,k)*comb(5,p),120)*s**(5-p)
                for p in range(4): c[p]+=Fr((-1)**k*comb(6,k)*comb(3,p),360)*s**(3-p)   # cb.Bext
        P.append(c)
    return P
PH=pieces(); DP=[[c[p+1]*(p+1) for p in range(5)]+[Fr(0)] for c in PH]
FL=[[sum(DP[j][p] for j in range(e+1,6)) for p in range(6)] for e in range(5)]
def local():      # 60 local functions as (component, coefficient dict (i,j))
    L=[]
    for a in range(6):
        for e in range(5): L.append((0,PH[a],FL[e],1))
    for e in range(5):
        for b in range(6): L.append((1,FL[e],PH[b],-1))
    return L
LOC=local(); mi=[(i,j) for i in range(6) for j in range(6)]
CF=[M_(36,60),M_(36,60)]
for m,(o,px,py,sg) in enumerate(LOC):
    for r,(i,j) in enumerate(mi): CF[o][r,m]=q(sg*px[i]*py[j])
HG=M_(36,36)
for r,(i,j) in enumerate(mi):
    for s_,(k,l) in enumerate(mi): HG[r,s_]=Q(1,(i+k+1)*(j+l+1))
EX=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
def poly2(q0,c0):  # 6 global monomials in local monomials of cell q0
    P=M_(36,6); s=(q0[0]-c0[0],q0[1]-c0[1])
    for a,(m,n) in enumerate(EX):
        for i in range(m+1):
            for j in range(n+1): P[mi.index((i,j)),a]=Q(comb(m,i)*comb(n,j)*s[0]**(m-i)*s[1]**(n-j))
    return P
class XTq(XT):     # min-norm tie in exact arithmetic
    def tie1(s,e,g_):
        bd={}
        for p,sg in zip(ends(e),(-1,1)):
            for n_,c in ([(p,Fr(1))] if s.s.inner(p) else s.s.tieq(p)): bd[n_]=bd.get(n_,Fr(0))+sg*c
        ks=list(bd); a0,a1=min(k[0] for k in ks)-g_,max(k[0] for k in ks)+g_; b0,b1=min(k[1] for k in ks)-g_,max(k[1] for k in ks)+g_
        nd=[(a,b) for a in range(a0,a1+1) for b in range(b0,b1+1) if s.s.inner((a,b))]; ni={k:i for i,k in enumerate(nd)}
        E=[(o,a,b) for o in (0,1) for a,b in nd if ends((o,a,b))[1] in ni and s.free((o,a,b))]
        P=[(o,i,j) for o in (0,1) for i in range(6 if o==0 else 5) for j in range(5 if o==0 else 6)]
        A=M_(len(nd)+60,len(E)+1)
        for k,c in bd.items(): A[ni[k],len(E)]=q(c)
        pt=lambda o,a,b:(Fr(2*a+(1 if o else 0)-2*a0,2),Fr(2*b+(0 if o else 1)-2*b0,2))
        for m,(o,a,b) in enumerate(E):
            p,r=ends((o,a,b)); A[ni[p],m]=-1; A[ni[r],m]=1; x,y=pt(o,a,b)
            for n_,(o2,i,j) in enumerate(P):
                if o==o2: A[len(nd)+n_,m]=q(x**i*y**j)
        x,y=pt(*e)
        for n_,(o2,i,j) in enumerate(P):
            if o2==e[0]: A[len(nd)+n_,len(E)]=q(x**i*y**j)
        R,rk=A.rref(); n=len(E)
        if any(all(R[r,c]==0 for c in range(n)) for r in range(rk)): return [],1.
        Rm=flint.fmpq_mat(rk,n,[R[r,c] for r in range(rk) for c in range(n)]); b=flint.fmpq_mat(rk,1,[R[r,n] for r in range(rk)])
        X=Rm.transpose()*(Rm*Rm.transpose()).solve(b)
        return [(E[m],X[m,0]) for m in range(n) if X[m,0]!=0],0.
class SpQ(Sp):
    def tieq(s,j):
        s.tie(j) if j not in s.t else 0
        nz=s.t[j]; lx=min(a for (a,b),_ in nz); ly=min(b for (a,b),_ in nz)
        def lag(t):
            o=[]
            for k in range(6):
                v=Fr(1)
                for m in range(6):
                    if m!=k: v*=Fr(t-m,k-m)
                o.append(v)
            return o
        X,Y=lag(j[0]-lx),lag(j[1]-ly); r=[((lx+a,ly+b),X[a]*Y[b]) for a in range(6) for b in range(6)]
        assert max(abs(float(c)-d) for (_,c),(_,d) in zip(r,nz))<1e-6*max(1,max(abs(d) for _,d in nz)); return r   # zeros kept: they set the box of the minimum-norm tie, as in x4.py
# --- rules in mp (transcription of o3.rule/rules, same nodes) ---
def gauss(n):
    X=[];W=[]
    for k in range(1,n+1):
        x=mp.cos(mp.pi*(k-mp.mpf(1)/4)/(n+mp.mpf(1)/2))
        for _ in range(60):
            p0,p1=mp.mpf(1),x
            for m in range(2,n+1): p0,p1=p1,((2*m-1)*x*p1-(m-1)*p0)/m
            d=n*(x*p1-p0)/(x*x-1); dx=p1/d; x-=dx
            if abs(dx)<mp.mpf(10)**(-mp.mp.dps+3): break
        p0,p1=mp.mpf(1),x
        for m in range(2,n+1): p0,p1=p1,((2*m-1)*x*p1-(m-1)*p0)/m
        d=n*(x*p1-p0)/(x*x-1); X.append((1+x)/2); W.append(1/((1-x*x)*d*d))
    return X,W
def md(t):
    t=mp.mpf(t); f=t-2*mp.floor(t/2); return mp.mpf(0) if f>=2 else f
def sgu(t): t=md(t); return (1,t) if t<1 else (-1,t-1)
def gam(t): s,u=sgu(t); return s*(4*u**3-6*u*u+1)
def dgam(t): s,u=sgu(t); return s*(12*u*u-12*u)
class Gen:
    def __init__(s,D,e0,e1,c): s.a=D*c/24; s.p=D*e0/2; s.q=D*e1/2; s.t=D*e1
    def fwd(s,X,y): return y+s.t+s.a*dgam(X-s.p)*gam(y+s.q)
    def jac(s,X,y): return 1+s.a*dgam(X-s.p)*dgam(y+s.q)
    def inv(s,X,Y):
        y=Y-s.t
        for _ in range(40): y=Y-s.t-s.a*dgam(X-s.p)*gam(y+s.q)
        return y
def rule(ph,K,cx,cy,off,n,tr=None):
    i,k=K; X0,Y0=mp.mpf(ph.c[0]),mp.mpf(ph.c[1]); R=mp.mpf(ph.r); one=mp.mpf(1)
    offs=[(c,(off if tr is None else (lambda x,c=c: tr.fwd(x,c)-c))) for c in sorted(cy)]; br=[mp.mpf(i),mp.mpf(i+1)]+list(cx)+[X0-R,X0+R]
    for c,o in [(k,None),(k+1,None)]+offs:
        for sg in (-1,1):
            qq=R*R-(c-Y0)**2
            if qq<=0:
                if qq<-.2: continue
                qq=mp.mpf(0)
            x=X0+sg*mp.sqrt(qq)
            if o is not None:
                ok=True
                for _ in range(80):
                    qq=R*R-(c+o(x)-Y0)**2
                    if qq<0: ok=False; break
                    x=X0+sg*mp.sqrt(qq)
                if not ok: continue
            br.append(x)
    br=sorted(b for b in br if i<=b<=i+1); g,w=gauss(n); out=[]; eps=mp.mpf(10)**(-mp.mp.dps+8)
    for a,b in zip(br[:-1],br[1:]):
        if b-a<eps: continue
        for gi,wi in zip(g,w):
            x=a+(b-a)*gi; qq=max(R*R-(x-X0)**2,mp.mpf(0)); s_=mp.sqrt(qq); ins=X0-R<x<X0+R
            cv=[mp.mpf(k)]+[c+o(x) for c,o in offs]+[mp.mpf(k+1)]; cv=[min(max(v,k),k+1) for v in cv]
            bands=([(Y0-s_,Y0+s_)] if ins else []) if ph.inn else ([(-mp.inf,Y0-s_),(Y0+s_,mp.inf)] if ins else [(-mp.inf,Y0),(Y0,mp.inf)])
            for lo,hi in bands:
                for u,v in zip(cv[:-1],cv[1:]):
                    p=max(u,lo); l=min(v,hi)-p
                    if l<=0: continue
                    if tr is None:
                        for gj,wj in zip(g,w): out.append((x,p+l*gj,(b-a)*wi*l*wj))
                    else:
                        P,Q_=tr.inv(x,p),tr.inv(x,p+l)
                        for gj,wj in zip(g,w): y0=P+(Q_-P)*gj; out.append((x,tr.fwd(x,y0),(b-a)*wi*(Q_-P)*wj*tr.jac(x,y0)))
    return [o for o in out if o[2]>0]
def moments(pts,K):
    m=[[mp.mpf(0)]*11 for _ in range(11)]
    for x,y,w in pts:
        X=[mp.mpf(1)];Y=[w]
        for _ in range(10): X.append(X[-1]*(x-K[0])); Y.append(Y[-1]*(y-K[1]))
        for i in range(11):
            Xi=X[i]; r=m[i]
            for j in range(11): r[j]+=Xi*Y[j]
    return m
def toq(x):  # exact rational of an mpf
    s,man,e,_=mp.mpf(x)._mpf_; v=int(man)*(-1 if s else 1); return Q(v*2**e) if e>=0 else Q(v,2**(-e))
def one(ph,ctr,W,d,D,c,K,nold=None):
    D_,c_=mp.mpf(D),mp.mpf(c); e=(int(d[0]),int(d[1])); xm,ym=K[0]+.5-ph.c[0],K[1]+.5-ph.c[1]; assert not abs(xm)>abs(ym), 'swapped piece'
    n=12 if ph.full(*K) else 24
    def b(x): s,u=sgu(x+D_*e[0]/2); return D_*c_/2*(u*u-u)*s
    o1=lambda x:D_*e[1]+b(x-D_*e[0]); o2=lambda x:-D_*e[1]-b(x); cx=lambda s:[v for v in (K[0]+s*D_*e[0],K[0]+1+s*D_*e[0]) if K[0]<v<K[0]+1]
    ra=rule(ph,K,cx(1),[K[1]-1,K[1],K[1]+1],o1,nold or n,Gen(D_,e[0],e[1],c_) if c else None); rb=rule(ph,K,cx(-1),[K[1],K[1]+1],o2,n)
    ma,mb=moments(ra,K),moments(rb,K); f=ma[0][0]/mb[0][0]; dm=[[ma[i][j]-f*mb[i][j] for j in range(11)] for i in range(11)]
    dl=M_(36,36);MA=M_(36,36)
    for r,(i,j) in enumerate(mi):
        for s_,(k,l) in enumerate(mi): dl[r,s_]=toq(dm[i+k][j+l]); MA[r,s_]=toq(ma[i+k][j+l])
    s=SpQ(ph); xt=XTq(s,0); c0=ctr
    nodes=[j for j in ((ctr[0]+a,ctr[1]+b_) for a in range(-W,W+1) for b_ in range(-W,W+1)) if s.inner(j)]
    ed=sorted({x for (a,b_) in nodes for x in ((0,a,b_),(0,a,b_-1),(1,a,b_),(1,a-1,b_)) if xt.free(x)}); ei={x:m for m,x in enumerate(ed)}; N=len(ed)
    loc=lambda q_:[(0,q_[0]+a-2,q_[1]+b_-2) for a in range(6) for b_ in range(5)]+[(1,q_[0]+a-2,q_[1]+b_-2) for a in range(5) for b_ in range(6)]
    rl=lambda x:[(x,Q(1))] if xt.free(x) else xt.tie(x)
    def TC(q0):
        M=M_(60,N)
        for m,x in enumerate(loc(q0)):
            for k,w in rl(x):
                if k in ei: M[m,ei[k]]+=w
        return M
    rd=set()
    for x in loc(K):
        for k,_ in rl(x): rd|=set(ends(k))
    P=sorted({(j[0]+a,j[1]+b_) for j in rd for a in range(-3,3) for b_ in range(-3,3) if s.full(j[0]+a,j[1]+b_)})
    def wt(q0):
        nx,ny=max(q0[0]-ph.c[0],ph.c[0]-q0[0]-1,0),max(q0[1]-ph.c[1],ph.c[1]-q0[1]-1,0); fx,fy=max(abs(q0[0]-ph.c[0]),abs(q0[0]+1-ph.c[0])),max(abs(q0[1]-ph.c[1]),abs(q0[1]+1-ph.c[1]))
        return min(1.,max(0.,2*((ph.r-np.hypot(fx,fy)) if ph.inn else (np.hypot(nx,ny)-ph.r))))
    H=M_(6,6);Hw=M_(6,6);G=M_(N,N);B=[M_(6,N),M_(6,N)];Bw=[M_(6,N),M_(6,N)]
    for q0 in P:
        T=TC(q0);p=poly2(q0,c0);w=q(float(wt(q0)));pg=p.transpose()*HG;h=pg*p;H+=h;Hw+=w*h
        for o in (0,1): V=CF[o]*T; G+=V.transpose()*HG*V; b_=pg*V; B[o]+=b_; Bw[o]+=w*b_
    for o in (0,1): G-=B[o].transpose()*H.solve(B[o])
    TK=TC(K); pK=poly2(K,c0); R=[CF[o]*TK-pK*Hw.solve(Bw[o]) for o in (0,1)]
    NN=R[0].transpose()*dl*R[0]+R[1].transpose()*dl*R[1]; CC=R[0].transpose()*MA*R[0]+R[1].transpose()*MA*R[1]
    LL=[pK.transpose()*dl*R[o] for o in (0,1)]
    # exact symmetric elimination of G with pivoting by size: independent coordinates S, rank exact
    act=[m for m in range(N) if G[m,m]!=0]; Gf=flint.fmpq_mat(len(act),len(act),[G[a,b_] for a in act for b_ in act]); _,rk=Gf.rref()
    mp_=lambda x:mp.mpf(int(x.p))/mp.mpf(int(x.q))
    prec=mp.mp.dps; mp.mp.dps=prec+30
    A=[[mp_(Gf[a,b_]) for b_ in range(len(act))] for a in range(len(act))]; n_=len(act); piv=[]; C=[]  # pivoted Cholesky, exactly rk steps
    rem=[A[a][a] for a in range(n_)]
    for _ in range(rk):
        m=max((a for a in range(n_) if a not in piv),key=lambda a:rem[a]); r=mp.sqrt(rem[m]); col=[(A[a][m]-sum(cc[a]*cc[m] for cc in C))/r for a in range(n_)]; piv.append(m); C.append(col); rem=[rem[a]-col[a]**2 for a in range(n_)]
    rest=max([abs(rem[a]) for a in range(n_) if a not in piv] or [mp.mpf(0)])
    S=[act[m] for m in piv]; Lc=mp.matrix(rk,rk)
    for a in range(rk):
        for b_ in range(a+1): Lc[a,b_]=C[b_][piv[a]]
    def ls(Bm):  # Lc^{-1} Bm  (columns)
        nr,nc=Bm.rows,Bm.cols; Xo=mp.matrix(nr,nc)
        for j in range(nc):
            for a in range(nr): Xo[a,j]=(Bm[a,j]-mp.fdot((Lc[a,t],Xo[t,j]) for t in range(a)))/Lc[a,a]
        return Xo
    sub=lambda Z,rows_,cols: mp.matrix([[mp_(Z[a,b_]) for b_ in cols] for a in rows_])
    fl=lambda Z,sc:np.array([[float(Z[a,b_]/sc) for b_ in range(Z.cols)] for a in range(Z.rows)])
    def eigs(Z): Y=ls(ls(sub(Z,S,S)).T); sc=max(abs(v) for v in Y) or mp.mpf(1); E=np.linalg.eigvalsh(fl(Y,sc)); return E,sc
    En,sn=eigs(NN); m1=max(mp.mpf(0),-mp.mpf(En[0])*sn); Ec,sc=eigs(CC); C2=mp.mpf(Ec[-1])*sc
    # orthonormal q_a (weighted): rows
    Lw=mp.cholesky(sub(Hw,range(6),range(6))); inv=mp.inverse(Lw)
    Y=mp.matrix(rk,12)
    for o in (0,1):
        Zt=ls((inv*sub(LL[o],range(6),S)).T)
        for a in range(rk):
            for j in range(6): Y[a,6*o+j]=Zt[a,j]
    sy=max(abs(v) for v in Y) or mp.mpf(1); m2=mp.mpf(np.linalg.norm(fl(Y,sy),2))*sy
    Ek=inv*sub(pK.transpose()*dl*pK,range(6),range(6))*inv.T; sK=mp.sqrt(sum(Ek[a,j]**2 for a in range(6) for j in range(1,6)))
    # null directions of G: r on K must vanish exactly ((b))
    ns=act; nullres=Q(0); piv_=set(S); fre=[a for a in act if a not in piv_]
    if fre:
        Gs=flint.fmpq_mat(rk,rk,[G[a,b_] for a in S for b_ in S]); X=Gs.solve(flint.fmpq_mat(rk,len(fre),[G[a,b_] for a in S for b_ in fre]))
        for o in (0,1):
            Rs=flint.fmpq_mat(36,rk,[R[o][r,a] for r in range(36) for a in S]); Rf=flint.fmpq_mat(36,len(fre),[R[o][r,a] for r in range(36) for a in fre]); Df=Rf-Rs*X
            nullres=max([nullres]+[abs(Df[r,j]) for r in range(36) for j in range(len(fre))])
    zero=[a for a in range(N) if a not in act]; z0=max([abs(R[o][r,a]) for o in (0,1) for r in range(36) for a in zero] or [Q(0)])
    # eps': orthonormal Legendre
    ep=mp.mpf(0)
    lg=lambda j:[(-1)**(j+p)*comb(j,p)*comb(j+p,p) for p in range(j+1)]
    for nx,ny in ((6,5),(5,6)):
        T=[(a,b_) for a in range(nx) for b_ in range(ny)]; Z=mp.matrix(30,30)
        LGM=mp.matrix(30,36)
        for r,(a,b_) in enumerate(T):
            for p,u in enumerate(lg(a)):
                for t,v in enumerate(lg(b_)): LGM[r,mi.index((p,t))]=u*v*mp.sqrt((2*a+1)*(2*b_+1))
        Z=LGM*sub(dl,range(36),range(36))*LGM.T; sz=max(abs(v) for v in Z) or mp.mpf(1); ep=max(ep,mp.mpf(np.abs(np.linalg.eigvalsh(fl(Z,sz))).max())*sz)
    mp.mp.dps=prec
    st=lambda x:mp.nstr(x,8)
    return dict(tool=dict(N=N,rank=rk,free=len(fre),P=len(P),pts=(len(ra),len(rb)),area_ratio_m1=st(f-1),area=st(ma[0][0]),chol_rest=st(rest),null_r=str(float(nullres)),zero_r=str(float(z0)),Pw=sum(wt(p)>0 for p in P)),C2=st(C2),val=dict(mu1=st(m1),mu2=st(m2),s=st(sK),eps=st(ep)))
if __name__=='__main__':
    mp.mp.dps=int(sys.argv[2]); PL={p[0]:p for p in places()}; t0=time.time()
    if sys.argv[1]=='tool':   # known answers from o3k.py: real (non-roundoff) mu
        for nm,K,N,mpn in (('in r=20 45 normal',(14,14),24,'kink'),('in r=6 45 normal',(3,5),24,'kink')):
            _,ph,ct,d=PL[nm]
            if mpn=='n3': r=one(ph,ct,4,d,1.8/N,(2*np.pi/N)**2,K,nold=6); r.pop('val') if 0 else None
            else: r=one(ph,ct,4,d,1.8/N,(2*np.pi/N)**2,K)
            print(nm,K,N,mpn,json.dumps(r,default=float),'%.0fs'%(time.time()-t0),flush=True)
    else:
        V={}
        nm='in r=20 vertex tangential'; _,ph,ct,d=PL[nm]
        for m,c in (('trans',0.),('kink',(2*np.pi/72)**2)):
            for K in ((2,19),(3,19)):
                r=one(ph,ct,4,d,1.8/72,c,K); print(m,K,json.dumps(r['tool'],default=float),r['C2'],'%.0fs'%(time.time()-t0),flush=True); V['%s %s'%(m,K)]=r
        json.dump(V,open('val_%s.json'%sys.argv[2],'w'),indent=1,default=float)
