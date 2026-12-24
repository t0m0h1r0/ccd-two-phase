import os
import os,sys; sys.dont_write_bytecode=True
import numpy as np
sys.path.insert(0,os.environ.get('CREST_A','.')+'/scratch-r2'); import r3g as G
from curve import phihat
R=G.R; N=G.N; NC=G.NC; h=1/N; P2=2*np.pi; th=P2/NC
c=(.5+.31*h)+1j*(.5+.17*h)+.25*np.exp(1j*th*np.arange(NC))/phihat(th)[0].real
S=R.Space(c,N,{'L':1.,'H':1.},ngc=16)
for ph in 'LH':
    X,Y,q=S.pts[ph]; B=G.bmat(S,ph,X,Y)[0].tocsr(); W=np.tile(q,2); nd=S.nodes[ph]; o=min(nd.values()); 
    I=np.array(sorted(nd,key=lambda t:nd[t])); f=phihat(P2*h)[0].real; print(ph,"off",S.off[ph],"列",B.shape[1],"節点",len(I),"番号",o) if N==24 else 0; oo=0 if B.shape[1]<S.off[ph]+len(I) else S.off[ph]; B=B[:,[nd[tuple(z)]+(oo if o==0 else 0) for z in I]]
    x=I*h; co=np.cos(P2*x[:,0]+.3)*np.cos(P2*x[:,1])/P2/f**2
    u=np.concatenate([-np.cos(P2*X+.3)*np.sin(P2*Y),np.sin(P2*X+.3)*np.cos(P2*Y)]); v=B@co
    k=float((v*W)@u/((v*W)@v)); sc=min((1.,h,1/h,-1.,-h,-1/h),key=lambda t:abs(k/t-1)); e=u-v*sc; t=(B.T@(W*e))*sc/h**6
    # 台の 6x6 セルが全部、相の満ちたセルか
    key=np.floor(X*N).astype(int)*N+np.floor(Y*N).astype(int); ar=np.bincount(key,q,N*N)*N*N; full=(ar>1-1e-9).reshape(N,N)
    lo=[(-3,3)]; inn=np.array([all(full[(i+a)%N,(j+b)%N] for a in range(-3,3) for b in range(-3,3)) for i,j in I])
    ang=np.angle((x[:,0]-c.real.mean()+.5)%1-.5+1j*((x[:,1]-c.imag.mean()+.5)%1-.5)); out=[]
    for l in (2,4,8,16,32):
        w=l*h/.25; 
        if w>np.pi: break
        a=b=0
        for t0 in np.linspace(-np.pi,np.pi,60,endpoint=False):
            d=np.abs((ang-t0+np.pi)%P2-np.pi); ch=np.where(d<w,np.cos(np.pi*d/2/w)**2,0)*~inn; a=max(a,abs(ch@t)); b=max(b,ch@abs(t))
        out.append('%d: %.2e / %.2e'%(l,a,b))
    print(N,ph,'k/倍率−1 %.1e'%(k/sc-1),'内 %.1e'%(abs(t[inn]).max() if inn.any() else np.nan),'切れた max %.2e'%abs(t[~inn]).max(),'全部の和 %.1e'%abs(t[~inn].sum()),'窓ℓ/h: 和/絶対値の和',out,flush=True)
