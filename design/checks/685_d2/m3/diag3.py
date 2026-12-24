from sup3 import *
def worst(cf,proj2):
    m=Mod(*cf);h=m.h;nt=len(m.tri);nf=len(m.flen);m.solve(np.zeros((nt,2)),np.zeros(nf))
    M=np.zeros((m.nb,2*nt+nf))
    for t,(k,i,A,cc,v) in enumerate(m.tri): M[m.off[k]:m.off[k]+v.shape[1],2*t:2*t+2]=np.sqrt(A)*v.T
    M[:,2*nt:]=(m.B.T @ sp.diags(np.sqrt(m.flen/h))).toarray()
    fr=np.setdiff1d(np.arange(len(m.X)),m.bd);G=(m.J.T @ M)[fr];G/=np.linalg.norm(G,axis=1)[:,None]
    sv=np.linalg.svd(G,compute_uv=False);Q,_=qr(G.T,mode='economic');I=M-(M @ Q) @ Q.T
    if proj2: I=I-(I @ Q) @ Q.T
    C=m.C.toarray()
    bad=np.abs(m.J.T @ I)[fr].max()                   # 射影の後の、連続の頂点の式の残り（0 の筈）
    nul=np.abs(np.ones(1))
    P=-np.linalg.pinv(C) @ I;cons=np.abs(C @ P+I).max()
    F=m.elen[:,None]*(P-P.mean(0));U,s,Vt=np.linalg.svd(F,full_matrices=False);x=Vt[0]
    # 別の経路: x を b,g として直に解く（道具 m.solve が自分で dt を整合させる）
    b=(x[:2*nt].reshape(nt,2))/np.sqrt([t[2] for t in m.tri])[:,None];g=x[2*nt:]/np.sqrt(h*m.flen)
    psi,dt,p,c=m.solve(b,g);r=m.read(b,dt,p)
    return 'G の最小の特異値 %.1e、射影の後の残り %.1e、整合 %.1e、sup S2 %.3g、直に解いた S1 %.3g S2 %.3g（整合 %.0e）'%(sv[-1],bad,cons,s[0]**2,r[0],r[1],c)
for k in (2,3):
    for sg in (1,-1):
        for eps in (1e-3,1e-4,1e-5):
            for p2 in (0,1): print(k,'内' if sg>0 else '外','%g'%eps,'2 回射影' if p2 else '1 回',worst((8,.5,.5,k/8+sg*eps/8),p2),flush=True)
