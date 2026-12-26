"""885 hK の手元の照らし（結果は 885_hK.md の 3・4 節）。円の上の、結びと拘束つきの空間を定義書 190 の 2・4 節から書いた物。
使い方：python 885_hK.py korn 18 3 ／ band 18 ／ stab 18 ／ w1 18 ／ raw 12,18,24（どれも 1 コア・数十秒の内。保証つきでない）"""
import sys, time
import numpy as np
import scipy.sparse as sp, scipy.linalg as la
from numpy.polynomial.legendre import leggauss
J={0:(8/15,0.,-9/10),1:(2/9,-2/5,4/15),-1:(2/9,2/5,4/15),2:(1/90,-1/20,11/60),-2:(1/90,1/20,11/60),3:(0,0,0),-3:(0,0,0)}
Hm=np.array([[t**k for k in range(6)] for t in (0.,1.)]);
Mx=np.zeros((6,6))
for i,t in enumerate((0.,1.)):
    for k in range(6):
        Mx[i*3,k]=t**k; Mx[i*3+1,k]=k*t**(k-1) if k>0 else 0; Mx[i*3+2,k]=k*(k-1)*t**(k-2) if k>1 else 0
P={c:np.linalg.solve(Mx,np.array(J[c]+J[c+1])) for c in range(-3,3)}
def phi(s,d=0):
    s=np.asarray(s,float); out=np.zeros_like(s); c=np.floor(s).astype(int)
    for k in range(-3,3):
        m=c==k
        if m.any(): out[m]=np.polyval(np.polyder(P[k][::-1],d) if d else P[k][::-1],s[m]-k)
    return out
def loc(x,d,N):  # x/h -> cell, 6 values
    i=np.floor(x).astype(int); t=x-i
    return i,np.stack([phi(t-a,d) for a in range(-2,4)],1)
def fieldmat(px,py,N,dx,dy):  # points in unit coordinates; psi derivative matrix (N^2 cols)
    h=1/N; i,bx=loc(px/h,dx,N); k,by=loc(py/h,dy,N); n=len(px)
    vals=(bx[:,:,None]*by[:,None,:]).reshape(n,36)/h**(dx+dy)
    A=(i[:,None]+np.arange(-2,4))%N; B=(k[:,None]+np.arange(-2,4))%N
    cols=(A[:,:,None]*N+B[:,None,:]).reshape(n,36)
    return sp.csr_matrix((vals.ravel(),(np.repeat(np.arange(n),36),cols.ravel())),shape=(n,N*N))
def quad(N,xc,yc,R,ng=6,ngc=12):
    h=1/N; g,w=leggauss(ng); g=(g+1)/2; w=w/2; gc,wc=leggauss(ngc); gc=(gc+1)/2; wc=wc/2
    pts=[[],[]]; cut=np.zeros((N,N),bool); ph=np.zeros((N,N),int)
    for i in range(N):
        for k in range(N):
            x0,x1,y0,y1=i*h,(i+1)*h,k*h,(k+1)*h
            nx=np.clip(xc,x0,x1); ny=np.clip(yc,y0,y1); dmin=np.hypot(nx-xc,ny-yc)
            dmax=max(np.hypot(a-xc,b-yc) for a in(x0,x1) for b in(y0,y1))
            if dmin>=R or dmax<=R:
                p=0 if dmax<=R else 1; ph[i,k]=p
                X,Y=np.meshgrid(x0+h*g,y0+h*g,indexing='ij'); W=np.outer(w,w)*h*h
                pts[p].append(np.stack([X.ravel(),Y.ravel(),W.ravel()],1)); continue
            cut[i,k]=True
            swap=abs((x0+x1)/2-xc)>abs((y0+y1)/2-yc)  # 縦の線か横の線か
            a0,a1,b0,b1,ac,bc=(y0,y1,x0,x1,yc,xc) if swap else (x0,x1,y0,y1,xc,yc)
            br=[a0,a1]
            for b in(b0,b1):
                if abs(b-bc)<R:
                    r=np.sqrt(R*R-(b-bc)**2); br+= [ac-r,ac+r]
            br+=[ac-R,ac+R]; br=np.unique([b for b in br if a0<=b<=a1])
            for s,e in zip(br[:-1],br[1:]):
                if e-s<1e-13: continue
                for q,wq in zip(gc,wc):
                    a=s+(e-s)*q; t=R*R-(a-ac)**2; cr=[b0,b1]
                    if t>0: cr+= [c for c in(bc-np.sqrt(t),bc+np.sqrt(t)) if b0<c<b1]
                    cr=sorted(cr)
                    for u,v in zip(cr[:-1],cr[1:]):
                        m=(u+v)/2; p=0 if (a-ac)**2+(m-bc)**2<R*R else 1
                        bb=u+(v-u)*gc; aa=np.full(ngc,a); ww=wq*(e-s)*wc*(v-u)
                        pts[p].append(np.stack([bb,aa,ww],1) if swap else np.stack([aa,bb,ww],1))
    return [np.concatenate(p) for p in pts],cut,ph
Lam=(1,63,321,1023,2561,5503)
def lag(d):  # 節点 0..5 から位置 d への重み
    return np.array([np.prod([(d-m)/(j-m) for m in range(6) if m!=j]) for j in range(6)])
def ties(N,cut,ph,p):
    own=(~cut)&(ph==p); act=own|cut
    inn=np.zeros((N,N),bool); use=np.zeros((N,N),bool)
    for a in range(-2,4):
        for b in range(-2,4):
            inn|=np.roll(np.roll(own,a,0),b,1); use|=np.roll(np.roll(act,a,0),b,1)
    blk=np.ones((N,N),bool)
    for a in range(6):
        for b in range(6): blk&=np.roll(np.roll(inn,-a,0),-b,1)
    num=-np.ones((N,N),int); num[inn]=np.arange(inn.sum()); r,c,v=[],[],[]
    for A,B in zip(*np.nonzero(inn)): r.append(A*N+B); c.append(num[A,B]); v.append(1.)
    for A,B in zip(*np.nonzero(use&~inn)):
        best=None
        for lx in range(A-10,A+6):
            for ly in range(B-10,B+6):
                if blk[lx%N,ly%N]:
                    dx=max(lx-A,0,A-lx-5); dy=max(ly-B,0,B-ly-5)
                    if max(dx,dy)>5: continue
                    key=(Lam[dx]*Lam[dy],dx+dy,lx-A,ly-B)
                    if best is None or key<best: best=key
        lx,ly=A+best[2],B+best[3]; wx,wy=lag(A-lx),lag(B-ly)
        for a in range(6):
            for b in range(6):
                if wx[a]*wy[b]!=0: r.append(A*N+B); c.append(num[(lx+a)%N,(ly+b)%N]); v.append(wx[a]*wy[b])
    return sp.csr_matrix((v,(r,c)),shape=(N*N,inn.sum()))
class Space:
    def __init__(s,N,xc,yc,R,Nc=None,ng=6,ngc=12):
        s.N=N; s.h=1/N; s.R=R; s.xc,s.yc=xc,yc; Nc=s.Nc=Nc or 2*N//3
        s.pts,cut,ph=quad(N,xc,yc,R,ng,ngc); s.E=[ties(N,cut,ph,p) for p in(0,1)]
        s.n=[e.shape[1] for e in s.E]; s.nt=sum(s.n)+2   # 0=内 1=外 ＋ 外の一様流 2
        s.U=[];s.V=[];s.PS=[]
        for p in(0,1):
            x,y=s.pts[p][:,0],s.pts[p][:,1]; s.U.append(s.wide(fieldmat(x,y,N,0,1)@ s.E[p],p,(1,0))); s.V.append(s.wide(-fieldmat(x,y,N,1,0)@ s.E[p],p,(0,1)))
        # 曲線（円。助変数 σ∈[0,Nc)）
        br=list(np.arange(0,Nc,.5))
        for k in range(N):
            for c0,f in((xc,np.arccos),(yc,np.arcsin)):
                t=(k*s.h-c0)/R
                if abs(t)<1:
                    a=f(t); br+= [(q%(2*np.pi))*Nc/2/np.pi for q in((a,-a) if f is np.arccos else (a,np.pi-a))]
        br=np.unique(np.array(br+[Nc])); g,w=leggauss(10); sg=np.concatenate([a+(b-a)*(g+1)/2 for a,b in zip(br[:-1],br[1:])]); W=np.concatenate([(b-a)*w/2 for a,b in zip(br[:-1],br[1:])])
        th=2*np.pi*sg/Nc; k=2*np.pi/Nc; X,Y=xc+R*np.cos(th),yc+R*np.sin(th); Xd,Yd=-R*k*np.sin(th),R*k*np.cos(th)
        s.sg,s.W,s.sp=sg,W,R*k; s.tr=[]
        for p in(0,1):
            u=s.wide(fieldmat(X,Y,N,0,1)@ s.E[p],p,(1,0)); v=s.wide(-fieldmat(X,Y,N,1,0)@ s.E[p],p,(0,1))
            s.tr.append((sp.diags(Yd)@ u-sp.diags(Xd)@ v, sp.diags(Xd)@ u+sp.diags(Yd)@ v))
        per=lambda z:(z+Nc/2)%Nc-Nc/2
        s.mu=np.stack([phi(per(sg-m-.5)) for m in range(Nc)]); s.nu=np.stack([phi(per(sg-m)) for m in range(Nc)])
        s.mud=np.stack([phi(per(sg-m-.5),1) for m in range(Nc)]); s.nud=np.stack([phi(per(sg-m),1) for m in range(Nc)])
        s.CN=np.asarray((s.mu*W)@ (s.tr[0][0]-s.tr[1][0]).toarray()); s.CT=np.asarray((s.nu*W)@ (s.tr[0][1]-s.tr[1][1]).toarray())
    def wide(s,A,p,c):
        n=A.shape[0]; Z=lambda m: sp.csr_matrix((n,m)); un=sp.csr_matrix(np.tile(np.array(c,float)*(p==1),(n,1)))
        return sp.hstack([A,Z(s.n[1]),un] if p==0 else [Z(s.n[0]),A,un]).tocsr()
    def gram(s,wt=(1,1),f=None):
        G=0
        for p in(0,1):
            w=s.pts[p][:,2]*wt[p]*(1 if f is None else f(s.pts[p][:,0],s.pts[p][:,1])); D=sp.diags(w)
            G=G+s.U[p].T@ D@ s.U[p]+s.V[p].T@ D@ s.V[p]
        return G.toarray()
    def grads(s):
        N=s.N; out=[]
        for p in(0,1):
            x,y=s.pts[p][:,0],s.pts[p][:,1]; f=lambda a,b:s.wide(fieldmat(x,y,N,a,b)@ s.E[p],p,(0,0))
            xy,yy,xx=f(1,1),f(0,2),f(2,0); D=sp.diags(s.pts[p][:,2])
            Gr=2*xy.T@ D@ xy+yy.T@ D@ yy+xx.T@ D@ xx; sh=yy-xx; Dd=2*xy.T@ D@ xy+.5*sh.T@ D@ sh
            out.append((Gr.toarray(),Dd.toarray()))
        return out
def nullZ(s):
    M=s.gram(); C=np.vstack([s.CN[:-1],s.CT]); d=1/np.sqrt(np.diag(M)); 
    e,Q=la.eigh(M*d[:,None]*d); keep=e>1e-10*e[-1]; B=(d[:,None]*Q[:,keep])/np.sqrt(e[keep])  # M-正規直交（ψ の定数を除く）
    CB=C@ B; CB/=np.linalg.norm(CB,axis=1)[:,None]; q,_=la.qr(CB.T); return B@ q[:,C.shape[0]:],B

def korn():
    N=int(sys.argv[1]); 
    for (dx,dy) in ((0,0),(.31,.17),(.5,.5))[:int(sys.argv[2])]:
        t=time.time(); s=Space(N,.5+dx/N,.5+dy/N,.26); A=[p[:,2].sum() for p in s.pts]
        Z,B=nullZ(s); M=s.gram(); print(N,dx,dy,'面積の誤り',A[0]-np.pi*.26**2,'dim',Z.shape[1],'直交',abs(Z.T@ M@ Z-np.eye(Z.shape[1])).max(),'拘束',abs(s.CN@ Z).max(),abs(s.CT@ Z).max())
        (gL,dL),(gH,dH)=s.grads(); r=lambda K:Z.T@ K@ Z
        gL,dL,gH,dH=map(r,(gL,dL,gH,dH))
        e,Q=la.eigh(gL+gH); print('  ∇の核',(e<1e-8*e[-1]).sum()); Q=Q[:,e>1e-8*e[-1]]; f=lambda K:Q.T@ K@ Q
        ev=lambda a,b:la.eigh(f(a),f(b),eigvals_only=True,subset_by_index=[Q.shape[1]-1]*2)[0]
        D=dL+dH
        print('  max |∇v|²/|D|²',ev(gL+gH,D),' 内',ev(gL,D),' 外',ev(gH,D)); 
        for k in(1e2,1e4): print('  粘性比 内/外',k,'max μ|∇v|²/μ|D|²',ev(k*gL+gH,k*dL+dH),' 外/内',ev(gL+k*gH,dL+k*dH))
        print('  逆不等式 h|∇v|/|v|',np.sqrt(la.eigh(gL+gH,eigvals_only=True)[-1])/N,'  %.1fs'%(time.time()-t))

def band():
    # (B)・系：帯の直しの大きさ。積率だけで、最小の直しの L² を厳密に（固有値で）
    N=int(sys.argv[1]); Nc=int(sys.argv[2]) if len(sys.argv)>2 else 2*N//3
    for (dx,dy) in ((0,0),(.31,.17)):
        s=Space(N,.5+dx/N,.5+dy/N,.26,Nc); h=s.h; ds=s.W*s.sp
        print(N,'Nc',Nc,'H/h',s.sp/h,(dx,dy))
        for rho in((1,1),(1e-2,1),(1e-3,1),(1,1e-3)):
            w=np.array(rho)/sum(rho)
            M=s.gram(rho); T=[(np.asarray((s.nu*s.W)@ (w[0]*s.tr[0][j]+w[1]*s.tr[1][j]).toarray())) for j in(0,1)]
            A=np.vstack([s.CN,s.CT,T[0],T[1].sum(0)[None]]); 
            d=1/np.sqrt(np.diag(M)); e,Q=la.eigh(M*d[:,None]*d); k=e>1e-10*e[-1]; B=(d[:,None]*Q[:,k])/np.sqrt(e[k])
            AB=A@ B; S=AB@ AB.T; ee,QQ=la.eigh(S); 
            big=ee>1e-9*ee[-1]; Sp=(QQ[:,big]/ee[big])@ QQ[:,big].T   # 核＝定数の試し 2 本
            rm=min(rho); n=s.Nc
            # 跳びのデータ：d_m=∮μ_m'Ψ。Ψ の最小の L²(Γ) ノルム（全部の Ψ）
            G=(s.mud*(s.W**1/s.sp))@ s.mud.T   # d=<μ'/sp·…>：Ψ のノルム² は ∮Ψ²ds
            def worst(idx,G,scale):
                # max d^T Sp d / d^T G^+ d ＝ 固有値 G^{1/2} Sp G^{1/2}
                g,q=la.eigh(G); g=np.maximum(g,0); R=(q*np.sqrt(g))@ q.T
                return np.sqrt(la.eigvalsh(R@ Sp[np.ix_(idx,idx)]@ R)[-1])*scale
            jn=np.arange(n); jt=n+jn; kn=2*n+jn
            GT=(s.nu*(s.W*s.sp))@ s.nu.T
            cN=worst(jn,G,h**.5)*1; cT=worst(jt,GT,h**-.5)
            GK=(s.nud*(s.W/s.sp))@ s.nud.T; cK=worst(kn,GK,h**.5)
            g1=np.array([[s.sp*s.Nc*s.sp**0]]); cI=np.sqrt(Sp[-1,-1])*np.sqrt(s.sp**2*(s.Nc*s.sp))/1*h**-.5
            print('  ρ内,外',rho,'階数',big.sum(),'/',len(ee),'(次に小さい %.1e)'%(ee[big][0]/ee[-1]),
                  ' /√ρ軽：法線の跳び %.3f 接線の跳び %.3f'%(cN/rm**.5,cT/rm**.5),' /√(ρの和)：K*の法線 %.3f (イ) %.3f'%(cK/sum(rho)**.5,cI/sum(rho)**.5))

def stab():
    # 重みつき：射影の σ^{±α} の安定（Z と、法線の拘束だけの空間）と、(W1) の最良近似の比
    N=int(sys.argv[1]); s=Space(N,.5+.31/N,.5+.17/N,.26,ng=5,ngc=8); h=s.h
    Z,B=nullZ(s); n=s.Nc
    CB=s.CN[:-1]@ B; q,_=la.qr(CB.T); ZN=B@ q[:,n-1:]
    def sig(K1,x0): 
        th=K1*h; return lambda x,y: th*th+(np.sin(np.pi*(x-x0[0]))**2+np.sin(np.pi*(y-x0[1]))**2)/np.pi**2
    def stab(Zb,rho,a,K1,x0):
        S=sig(K1,x0); K=Zb.T@ s.gram(rho)@ Zb; A=Zb.T@ s.gram(rho,lambda x,y:S(x,y)**a)@ Zb; Bm=Zb.T@ s.gram(rho,lambda x,y:S(x,y)**-a)@ Zb
        L=la.cholesky(Bm,lower=True); X=la.solve(K,L,assume_a='pos'); return np.sqrt(la.eigh(X.T@ A@ X,eigvals_only=True,subset_by_index=[X.shape[1]-1]*2)[0])
    pg=(.5+.31*h+.26,.5+.17*h); pi=(.5+.31*h+.26*np.cos(.7),.5+.17*h+.26*np.sin(.7)); pc=(.52,.51)
    print('N',N,'dim',Z.shape[1],ZN.shape[1])
    for rho in((1,1),(1e-2,1),(1e-3,1),(1,1e-3)):
        for a in(.55,.75,.95):
            print(' ρ内,外',rho,'α',a,'Z:',*['%.2f'%stab(Z,rho,a,K1,x0) for K1 in(1,2) for x0 in(pg,pi,pc)],' 法線だけ:',*['%.2f'%stab(ZN,rho,a,1,x0) for x0 in(pg,pi)],flush=True)

def w1():
    RH=((1,1),(1e-2,1),(1,1e-3))
    N=int(sys.argv[1]); s=Space(N,.5+.31/N,.5+.17/N,.26,ng=5,ngc=6); h=s.h; n=s.Nc
    Z,B=nullZ(s)
    # ψ の規準：相 0 の定数を ∮[ψ]=0 に。一様流の列は外す
    nl,nh=s.n
    Z0=Z@ la.null_space(Z[-2:]); th=2*np.pi*s.sg/n; X,Y=s.xc+.26*np.cos(th),s.yc+.26*np.sin(th)
    tp=[fieldmat(X,Y,N,0,0)@ s.E[p] for p in(0,1)]
    off=[slice(0,nl),slice(nl,nl+nh)]; avg=(s.W@ (tp[0]@ Z0[off[0]]-tp[1]@ Z0[off[1]]))/n
    def run(rho,a,K1,x0):
        T2=K1*K1*h*h; WW=ZZ=WZ=R=0
        for p in(0,1):
            x,y,w=s.pts[p].T; Sg=T2+(np.sin(np.pi*(x-x0[0]))**2+np.sin(np.pi*(y-x0[1]))**2)/np.pi**2
            om=Sg**a; gx=a*Sg**(a-1)*np.sin(2*np.pi*(x-x0[0]))/np.pi; gy=a*Sg**(a-1)*np.sin(2*np.pi*(y-x0[1]))/np.pi
            psi=np.asarray(fieldmat(x,y,N,0,0)@ (s.E[p]@ Z0[off[p]]))-(avg if p==0 else 0)
            for V,g,sg in((s.U[p],gy,1),(s.V[p],gx,-1)):
                v=np.asarray(V@ Z0); vz=np.asarray(V@ Z); W=om[:,None]*v+sg*g[:,None]*psi; d=(w*rho[p]/Sg**a)[:,None]
                WW=WW+W.T@ (d*W); WZ=WZ+vz.T@ (d*W); ZZ=ZZ+vz.T@ (d*vz); R=R+v.T@ ((w*rho[p]*Sg**a)[:,None]*v)
            R=R+psi.T@ ((w*rho[p]*Sg**(a-1))[:,None]*psi)
        E=WW-WZ.T@ la.solve(ZZ,WZ,assume_a='pos'); return np.sqrt(la.eigh(E,R,eigvals_only=True,subset_by_index=[Z0.shape[1]-1]*2)[0])
    pi=(.5+.31*h+.26*np.cos(.7),.5+.17*h+.26*np.sin(.7))
    for rho in RH:
        r=[run(rho,.75,K,pi) for K in(1,2,4)]; print(N,'ρ',rho,'α .75, K1=1,2,4：最良近似の比',*['%.3f'%v for v in r],' ×K1：',*['%.3f'%(v*K) for v,K in zip(r,(1,2,4))],flush=True)

def raw():
    # 帯（節点が Γ から 4h 以内）だけの場で：(B) の Ψ のデータと、生の法線のデータ d の比べ
    for N in map(int,sys.argv[1].split(',')):
        s=Space(N,.5+.31/N,.5+.17/N,.26,ng=5,ngc=8); h=s.h; n=s.Nc; ij=np.array([(a,b) for a in range(N) for b in range(N)])*h
        D=abs(np.hypot(ij[:,0]-s.xc,ij[:,1]-s.yc)-s.R)<=4*h
        # 内の節点の番号（結びの行列で、重み 1 の対角の行）
        sel=[]
        for p in(0,1):
            E=s.E[p].tocsr(); own=np.full(E.shape[1],-1)
            for r in range(N*N):
                a,b=E.indptr[r],E.indptr[r+1]
                if b-a==1 and E.data[a]==1. and own[E.indices[a]]<0: own[E.indices[a]]=r
            sel.append(D[own])
        sel=np.concatenate(sel+[np.array([False,False])])
        M=s.gram()[np.ix_(sel,sel)]; w=(.5,.5); T=[(np.asarray((s.nu*s.W)@ (w[0]*s.tr[0][j]+w[1]*s.tr[1][j]).toarray())) for j in(0,1)]
        A=np.vstack([s.CN,s.CT,T[0],T[1].sum(0)[None]])[:,sel]; d=1/np.sqrt(np.diag(M)); e,Q=la.eigh(M*d[:,None]*d); k=e>1e-10*e[-1]; B=(d[:,None]*Q[:,k])/np.sqrt(e[k])
        AB=A@ B; ee,QQ=la.eigh(AB@ AB.T); big=ee>1e-9*ee[-1]; Sp=((QQ[:,big]/ee[big])@ QQ[:,big].T)[:n,:n]
        def worst(G,sc):
            g,q=la.eigh(G); R=(q*np.sqrt(np.maximum(g,0)))@ q.T; one=np.ones(n)/np.sqrt(n); R=R-np.outer(one,one@ R); return np.sqrt(la.eigvalsh(R.T@ Sp@ R)[-1])*sc
        print(N,'階数',big.sum(),'/',len(ee),' (B)：min|r|/(h^-1/2|Ψ|)= %.3f'%worst((s.mud*(s.W/s.sp))@ s.mud.T,h**.5),'  生の d（和 0）：min|r|/(h^1/2|d|)= %.2f'%worst((s.mu*(s.W*s.sp))@ s.mu.T,h**-.5),flush=True)

if __name__=='__main__':
    f=globals()[sys.argv.pop(1)]; f()
