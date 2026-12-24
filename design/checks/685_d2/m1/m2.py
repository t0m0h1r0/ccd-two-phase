from m1 import *
def Pj(S,g,os,rho,h):
    M=0;r=0
    for ph,(a,b) in enumerate(((XA,XB),(XB,XA+1))):
        x,w=quad(os,h,a,b);E=S.ev(x,ph);M=M+rho[ph]*(E.T*w) @ E;r=r+rho[ph]*E.T @ (w*g(x,ph))
    return np.linalg.solve(M,r)
# P6
rng=np.random.default_rng(1);w=0
for _ in range(200):
    d=12;X=rng.standard_normal((d,d));W=X @ X.T/d+np.eye(d);ip=lambda a,b:a @ W @ b
    def pr(k):
        Z=rng.standard_normal((d,k));return Z @ np.linalg.solve(Z.T @ W @ Z,Z.T @ W),Z
    (P0,Z0),(Pm,Zm),(P1,Z1)=pr(6),pr(5),pr(7);I=np.eye(d);tau=.3
    A=rng.standard_normal((d,d));A=A @ A.T
    en=P0 @ rng.standard_normal(d);L=(I-P0) @ rng.standard_normal(d);Go=(I-P0) @ rng.standard_normal(d);M=(I-Pm) @ rng.standard_normal(d);Gn=L+Go;lv=rng.standard_normal(d)
    # <2(em-Pm(en-Gn)),v>+tau a(em,v)=tau l(v)
    c=np.linalg.solve(Zm.T @ (2*W+tau*A) @ Zm,Zm.T @ (2*W @ (en-Gn)+tau*lv));em=Zm @ c
    x=2*em-2*M-en+Gn;e1=P1 @ x;Q=I-P1;R=2*em-en+Go-2*M;de=(I-Pm) @ en;n2=lambda a:ip(a,a)
    rhs=n2(en)-2*tau*em @ A @ em+2*tau*lv @ em+4*ip(de,M)+n2(P1 @ L)+2*ip(P1 @ L,Go-2*M)+n2(Go-2*M)-2*ip(Q @ L,2*em-en)-n2(Q @ R)
    w=max(w,abs(n2(e1)-rhs)/(n2(e1)+n2(en)))
print('P6 恒等式の残差',w)
# P4
for rho in ((1.,1.),(1.,100.)):
  for lab in ('same','change'):
    pv=None
    for N in (16,32,64,128,256):
        h=1/N;tau=h*h/2;v=np.zeros(3)
        for t in ((.15,.35,.55,.75) if lab=='same' else (0.,)):
            o0=XA+t*h if lab=='same' else XA-.3*tau; S0=Space(N,o0,0.);S1=Space(N,o0+(tau if lab=='same' else .6*tau),0.);os=[S0.off,S1.off]
            r=lambda x,ph:np.cos(2*np.pi*x) if ph==0 else 0*x
            c=Pj(S0,r,os,rho,h);Lf=lambda x,ph:r(x,ph)-S0.ev(x,ph) @ c;d=Pj(S1,Lf,os,rho,h);q=np.zeros(2)
            for ph,(a,b) in enumerate(((XA,XB),(XB,XA+1))):
                x,w_=quad(os,h,a,b);q+=rho[ph]*np.array([np.sum(w_*Lf(x,ph)**2),np.sum(w_*(S1.ev(x,ph) @ d)**2)])
            v[:2]=np.maximum(v[:2],q**.5)
        v=v[:2];print('P4',rho,lab,N,v,'' if pv is None else np.log2(pv/v));pv=v
# P5
def band(R0,R1):
    h=R0['h'];K=range(0,len(R0['hist']),max(1,len(R0['hist'])//200));g=0
    for k in K:
        (Sa,ya),(Sb,yb)=R0['hist'][k],R1['hist'][k]
        for ph,(a,b) in enumerate(((XA,XA+3*h),(XA+1-3*h,XA+1))):
            x,w_=quad([Sa.off],h,a+1e-12,b-1e-12);g+=np.sum(w_*(Sa.ev(x,ph,1) @ ya-Sb.ev(x,ph,1) @ yb)**2)
    return (g/len(K)*len(R0['hist'])*R0['tau'])**.5
for mode in ('move','flip'):
    pv=None
    for N in (16,24,36,54,81):
        a=(N,(1.,10.),(1.,1.));v=band(run(*a,0.,mode),run(*a,20.,mode));print('P5',mode,N,'%.3e'%v,'' if pv is None else '%.2f'%(np.log(pv[1]/v)/np.log(N/pv[0])),flush=True);pv=(N,v)
