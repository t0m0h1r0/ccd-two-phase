# pieces for Theta o Psi, sheet C5-C10 with the cutting order of C7 (1)-(5): bands at vertical x vertical crossings, columns between neighbouring vertical lines, blended cuts at every crossing of the horizontal lines (cell lines, mid lines, arc, band lines)
import numpy as np
from functools import lru_cache
from o3 import gam
from tile import Tile as T0
STAT={}
def reset(): STAT.clear(); STAT.update(pc=0,ab=0.,minJ=1.,drop=0,dropA=0.,cross=0,scale=0.,neg=0,sumA=0.,bad=0)
reset()
@lru_cache(None)
def GL(n): g,w=np.polynomial.legendre.leggauss(n); return (g+1)/2,w/2
def psi0(v,a,b):
    if hasattr(v,'v'): return -psi0(v.v,b,a)
    return v.U*(np.sin(v.k*(b-v.ys))/v.k if v.k else b)-v.V*(np.sin(v.k*(a-v.xs))/v.k if v.k else a)+v.c*gam(a)*gam(b)
class Tile(T0):
    c8=True; NS_=33
    def __init__(s,ph,K,D,vel,side,cut,psi,th):
        super().__init__(ph,K,D,vel,side,cut); s.psi,s.th=psi,th; s.o=np.array([K[0]+.5,K[1]+.5]); s.far=th is None or abs(np.hypot(*(s.o-np.array(ph.c)))-ph.r)>th.W+.75; s.st={}; s.fin=True
    def F(s,x,y,jac=True):
        if not jac: X,Y=s.psi.fwd(x,y); return (X,Y) if s.far else s.th.fwd(X,Y)
        X,Y,A=s.psi.fwd(x,y,True)
        if s.far: return X,Y,A
        X,Y,B=s.th.fwd(X,Y,True); return X,Y,B@A
    def fwd(s,x,y): return s.F(x,y,False)
    def newton(s,key,z,z0,g):   # z unknown along the line; warm start from the last call of the same shape
        w=s.st.get(key); w=z0() if w is None or w.shape!=z.shape else w; tol=3e-15 if s.fin else 1e-7
        for _ in range(9):
            r,dr,sl=g(w); e=r/dr; w=w-e
            if np.abs(e).max(initial=0.)<max(tol,4e-16*(np.abs(w).max(initial=0.))): break
        s.st[key]=w; return w,sl
    def V(s,l,y):
        t=l[0]
        if t=='b': (p,dp),(q,dq)=s.V(l[1],y),s.V(l[2],y); return p+l[3]*(q-p),dp+l[3]*(dq-dp)
        if t=='s': return np.full_like(y,l[1]),0*y
        if t=='m': return T0.V(s,l,y)
        def g(x): X,Y,J=s.F(x,y); return X-l[1],J[...,0,0],-J[...,0,1]/J[...,0,0]
        return s.newton(l,y,lambda:T0.V(s,l,y)[0],g)
    def H(s,l,x):
        t=l[0]; R=s.ph.r; cx,cy=s.ph.c
        if t not in 'cn': return T0.H(s,l,x)
        def g(y):
            X,Y,J=s.F(x,y)
            if t=='c': return Y-l[1],J[...,1,1],-J[...,1,0]/J[...,1,1]
            r=np.hypot(X-cx,Y-cy); a,b=(X-cx)/r,(Y-cy)/r; gy=a*J[...,0,1]+b*J[...,1,1]; return r-R,gy,-(a*J[...,0,0]+b*J[...,1,0])/gy
        return s.newton(l,x,lambda:T0.H(s,l,x)[0],g)
    def YS(s,L,R,h,sv):   # height where the blended line s meets the horizontal line h
        y=np.full_like(sv,s.o[1]); s.fin=False
        for k in range(12):
            l,r=s.V(L,y)[0],s.V(R,y)[0]; x=l+sv*(r-l); yn,sl=s.H(h,x); e=np.abs(yn-y).max(); y=yn
            if s.fin: break
            if e<1e-6: s.fin=True
        for k in range(6):
            l,r=s.V(L,y)[0],s.V(R,y)[0]; x=l+sv*(r-l); yn,sl=s.H(h,x); e=np.abs(yn-y).max(); y=yn
            if e<4e-15: break
        s.fin=True; return y,x
    def pieces(s):
        i,k=s.K; b,o=('c','s') if s.side=='new' else ('s','c'); full=bool(s.ph.full(*s.K)); below=(s.sg>0)==s.ph.inn
        VL=[(b,float(i)),(b,i+1.),(o,float(i)),(o,i+1.)]+([('m',float(i)),('m',i+1.)] if s.cut else []); HL=[(b,float(k)),(b,k+1.),(o,float(k)),(o,k+1.)]+([('m',float(k)),('m',k+1.)] if s.cut else []); arc=None if full else (('n',) if s.side=='new' else ('o',))
        ys=np.linspace(k-.17,k+1.17,68); X=[s.V(l,ys)[0] for l in VL]; hs=[]
        for a in range(len(VL)):
            for c in range(a+1,len(VL)):
                d=X[a]-X[c]
                for j in np.nonzero((d[:-1]<0)!=(d[1:]<0))[0]:
                    y=s.root(lambda q:(lambda z:float((s.V(VL[a],z)[0]-s.V(VL[c],z)[0])[0]))(np.array([q])),ys[j],ys[j+1],d[j],d[j+1]); x=np.array([X[a][j]]); lo,hi=[float(s.H(l,x)[0][0]) for l in HL[:2]]
                    if lo<y<hi: hs.append(y)
        hs=sorted(hs); hs=[h for n,h in enumerate(hs) if n==0 or h-hs[n-1]>1e-12]; bl=[('l',0.,h,0.) for h in hs]; y0=[k-.16]+hs+[k+1.16]
        for n in range(len(y0)-1):
            ylo,yhi=[float(np.clip(z,k-.0,k+1.)) for z in (y0[n],y0[n+1])]; ym=np.array([.5*(max(y0[n],k)+min(y0[n+1],k+1.))]) if yhi>ylo else np.array([.5*(y0[n]+y0[n+1])])
            pos=sorted((float(s.V(l,ym)[0][0]),j) for j,l in enumerate(VL)); idx=[j for _,j in pos]; a,c=sorted((idx.index(0),idx.index(1))); band=bl[max(n-1,0):n]+bl[n:n+1]; lob=bl[n-1] if n else None; hib=bl[n] if n<len(bl) else None
            for u in range(a,c): yield from s.column(VL[idx[u]],VL[idx[u+1]],HL,lob,hib,arc,below)
    @staticmethod
    def root(f,a,b,fa,fb):   # regula falsi with bisection safeguard (Illinois)
        for _ in range(60):
            if fa==fb or abs(b-a)<1e-15: break
            c=b-fb*(b-a)/(fb-fa); fc=f(c)
            if fc==0 or abs(fc)<2e-16: return c
            if (fc<0)!=(fb<0): a,fa=b,fb
            else: fa*=.5
            if abs(c-b)<3e-15: return c
            b,fb=c,fc
        return b
    def column(s,L,R,HL,lob,hib,arc,below):
        ln=HL+[l for l in (lob,hib,arc) if l is not None]; sv=np.linspace(1e-9,1-1e-9,s.NS_); Y=[s.YS(L,R,l,sv)[0] for l in ln]; J=lambda l:ln.index(l); cuts=[]
        lo=np.maximum(Y[0],Y[J(lob)]) if lob else Y[0]; hi=np.minimum(Y[1],Y[J(hib)]) if hib else Y[1]
        if arc is not None: hi,lo=(np.minimum(hi,Y[-1]),lo) if below else (hi,np.maximum(lo,Y[-1]))
        if (hi<=lo-1e-9).all(): return
        for a in range(len(ln)):
            for c in range(a+1,len(ln)):
                d=Y[a]-Y[c]
                for j in np.nonzero((d[:-1]<0)!=(d[1:]<0))[0]:
                    if min(Y[a][j],Y[a][j+1])>max(hi[j],hi[j+1])+.05 or max(Y[a][j],Y[a][j+1])<min(lo[j],lo[j+1])-.05: continue
                    cuts.append(s.root(lambda q:(lambda z:float((s.YS(L,R,ln[a],z)[0]-s.YS(L,R,ln[c],z)[0])[0]))(np.array([q])),sv[j],sv[j+1],d[j],d[j+1]))
        cuts=sorted(cuts); cuts=[0.]+[q for n,q in enumerate(cuts) if 1e-12<q<1-1e-12 and (n==0 or q-cuts[n-1]>1e-12)]+[1.]
        mk=lambda q:L if q==0. else (R if q==1. else ('b',L,R,q))
        for q0,q1 in zip(cuts[:-1],cuts[1:]):
            m=np.array([.5*(q0+q1)]); h=sorted((float(s.YS(L,R,l,m)[0][0]),j) for j,l in enumerate(ln)); v={j:y for y,j in h}
            lo=max([v[0]]+([v[J(lob)]] if lob else [])+([v[J(arc)]] if arc is not None and not below else [])); hi=min([v[1]]+([v[J(hib)]] if hib else [])+([v[J(arc)]] if arc is not None and below else []))
            seq=[z for z in h if lo<=z[0]<=hi]
            for (ya,ja),(yb,jb) in zip(seq[:-1],seq[1:]):
                if yb>ya: yield mk(q0),mk(q1),ln[ja],ln[jb],L,R
    # ---- closed-form area
    def S(s,x,y):
        v=s.vel; X,Y=s.psi.mid(x,y); D=2*s.a; u=v(X,Y); ps=lambda a,b:D*psi0(v,a,b); r=(X-s.o[0])*D*u[1]+ps(X,Y)-ps(*s.o)
        if s.far: return r
        X1,Y1=2*X-x,2*Y-y; M=s.th.mid(X1,Y1); Vt,_=s.th.vel(M[...,0],M[...,1]); q,d,*_=s.th.c1.frame(M[...,0],M[...,1]); ch=s.th.chi(d)[0]; return r+(M[...,0]-s.o[0])*Vt[...,1]-np.where(ch>0,s.th.E(q)*ch,0.)
    def arcint(s,a,b): cx,cy=s.ph.c; R=s.ph.r; ta,tb=np.arctan2(a[1]-cy,a[0]-cx),np.arctan2(b[1]-cy,b[0]-cx); d=tb-ta; m=.5*(ta+tb); return (cx-s.o[0])*(b[1]-a[1])+R*R/2*(d+np.sin(d)*np.cos(2*m))
    def edge(s,l,ax,p,q):
        t=l[0]; xK=s.o[0]
        if t=='s': return (l[1]-xK)*(q[1]-p[1]) if ax==0 else 0.
        if t=='l': return 0.
        if t=='o': return s.arcint(p,q)
        if t in 'cn':
            x=np.array([p[0],q[0]]);y=np.array([p[1],q[1]]); Sv=s.S(x,y); dS=Sv[1]-Sv[0]
            if t=='c' and ax==1: return -dS
            X1,Y1=s.fwd(x,y); return (s.arcint((X1[0],Y1[0]),(X1[1],Y1[1])) if t=='n' else (l[1]-xK)*(Y1[1]-Y1[0]))-dS
        g,w=GL(24); s.st.clear()
        if ax==0: y=p[1]+(q[1]-p[1])*g; return float((w*(s.V(l,y)[0]-xK)).sum()*(q[1]-p[1]))
        x=p[0]+(q[0]-p[0])*g; return float((w*(x-xK)*s.H(l,x)[1]).sum()*(q[0]-p[0]))
    def cor(s,v,h):
        y=s.o[1:2]*1.
        for _ in range(25):
            x=s.V(v,y)[0]; yn=s.H(h,x)[0]; e=abs(yn[0]-y[0]); y=yn
            if e<4e-15: break
        return float(x[0]),float(y[0])
    def crossing(s,x,y,L0,R0):
        if s.far: return False
        s.st.clear(); x=np.concatenate([x,s.V(L0,y)[0],s.V(R0,y)[0]]); y=np.concatenate([y]*3); X,Y=s.psi.fwd(x,y); M=s.th.mid(X,Y); d=np.abs(s.th.c1.frame(M[...,0],M[...,1])[1]); m=2*s.th.gap; return any(d.min()-m<z<d.max()+m for z in (s.th.a0,s.th.W))
    def one_rule(s,L,R,B,T,n):
        g,w=GL(n); S,T_=[z.ravel() for z in np.meshgrid(g,g,indexing='ij')]; WW=np.outer(w,w).ravel(); x=np.full_like(S,s.o[0]); y=np.full_like(S,s.o[1]); s.st.clear(); s.fin=False
        for _ in range(20):
            was=s.fin; l,dl=s.V(L,y);r,dr=s.V(R,y);xn=l+S*(r-l);b,db=s.H(B,xn);t,dt=s.H(T,xn);yn=b+T_*(t-b); e=max(np.abs(xn-x).max(),np.abs(yn-y).max()); x,y=xn,yn
            if e<8e-15 and was: break
            if e<1e-5: s.fin=True
        s.fin=True; al=dl+S*(dr-dl);be=db+T_*(dt-db); return x,y,WW*(r-l)*(t-b)/(1-al*be),float(np.abs(al).max()*np.abs(be).max()),min(float((r-l).min()),float((t-b).min()))
    def rule(s,N):
        f=(N/24)**(1/6); o=[]; Z=STAT
        for L,R,B,T,L0,R0 in s.pieces():
            arc=B[0] in 'no' or T[0] in 'no'; c=[s.cor(v,h) for v,h in ((L,B),(R,B),(R,T),(L,T))]; A=s.edge(B,1,c[0],c[1])+s.edge(R,0,c[1],c[2])+s.edge(T,1,c[2],c[3])+s.edge(L,0,c[3],c[0]); Z['sumA']+=A
            if abs(A)<1e-13: Z['drop']+=1; Z['dropA']+=abs(A); continue
            nb=24 if arc else 12; cr=False
            if not s.far: z=s.one_rule(L,R,B,T,4); cr=s.crossing(np.append(z[0],[q[0] for q in c]),np.append(z[1],[q[1] for q in c]),L0,R0)
            n=int(np.ceil(nb*f-1e-9)) if cr else nb; x,y,W,ab,mj=s.one_rule(L,R,B,T,n); bad=(W<=0).sum() or ab>=1 or mj<=0; Z['bad']+=bool(bad); Z['pc']+=1; Z['cross']+=bool(cr); Z['ab']=max(Z['ab'],ab); Z['minJ']=min(Z['minJ'],mj); Z['neg']+=int((W<=0).sum()); Z['scale']=max(Z['scale'],abs(W.sum()-A)); o.append((x,y,W*(A/W.sum()) if s.c8 else W))
        if not o: return None
        x,y,W=[np.concatenate(z) for z in zip(*o)]
        if s.side=='new': x,y=s.fwd(x,y)
        return x,y,W
