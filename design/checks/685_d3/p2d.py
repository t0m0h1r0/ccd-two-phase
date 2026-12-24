import os
"""射影 1 回。env: N NC NG RHO OFF"""
import os,sys,json,time; sys.dont_write_bytecode=True
import numpy as np
sys.path.insert(0,os.environ.get('CREST_A','.')+'/scratch-r2'); import r3g as G
RM=G.RM;R=G.R;N=RM.N;NC=RM.NC;h=1./N
R0=.25; tau=1.8*h*h; eps=float(os.environ.get('EPS',.5*tau*tau)); Rm=R0+eps
off=[float(t) for t in os.environ['OFFC'].split(',')]; ctr=np.array([.5+off[0]*h,.5+off[1]*h]); RH=float(os.environ.get('RHOX','1')); rh={'L':1.,'H':RH}; wl=1/(1+RH)
C=.05
def circle():
    th=2*np.pi/NC; from curve import phihat
    return ctr[0]+1j*ctr[1]+Rm*np.exp(1j*th*np.arange(NC))/phihat(th)[0].real
def rad(fun):  # Psi(q), q=r^2 : u=dPsi/dy, v=-dPsi/dx （fun は dPsi/dq）
    def f(ph,x,y):
        X,Y=x-ctr[0],y-ctr[1]; X=X-np.round(X);Y=Y-np.round(Y); d=fun(X*X+Y*Y) if ph=='H' else 0*x; return 2*Y*d,-2*X*d
    return f
E=lambda s:np.exp(-(s/C)**2)
def dj(q): s=q-Rm**2; return E(s)*(1-2*s*s/C**2)/(2*Rm)           # Psi=s E/(2Rm): |u|=1 on Rm
def d1(q): s=q-R0**2; return E(s)*(2*s-2*s**3/C**2)/(8*R0**2)      # Psi=s^2 E/(8R0^2) ~ (r-R0)^2/2
f0=lambda ph,x,y:(-np.cos(2*np.pi*x+.3)*np.sin(2*np.pi*y),np.sin(2*np.pi*x+.3)*np.cos(2*np.pi*y))
j=rad(dj);f1=rad(d1); a=float(d1(Rm**2)*2*Rm)                        # f1 の Rm での接線の値
def jv(ph,x,y):
    p=2*np.pi; X,Y=x-ctr[0],y-ctr[1]; X=X-np.round(X);Y=Y-np.round(Y); q=X*X+Y*Y; s=q-Rm**2; psi=s*E(s)/(2*Rm); g_=1+.8*np.sin(p*x+.7)+.6*np.cos(p*y); u,v=j(ph,x,y); m=1. if ph=='H' else 0.
    return u*g_+m*psi*(-.6*p*np.sin(p*y)),v*g_-m*psi*(.8*p*np.cos(p*x+.7))
add=lambda *t:(lambda ph,x,y:tuple(sum(c*np.asarray(f(ph,x,y)[k]) for c,f in t) for k in(0,1)))
F={'j':j,'jv':jv,'w':add((1,f0),(1,f1)),'wb':add((1,f0),(1,f1),(-a,j)),'f0':f0,'const':lambda ph,x,y:(1+0*x,.5+0*x)}
t0=time.time(); P=RM.space(circle()); S,Z=P['S'],P['Z']; op=P['op']; w=S.wsig; sp=np.hypot(*S.Xp.T)
Phi=np.stack([G.pphi(S.sig-m,NC) for m in range(NC)],0); dPhi=np.stack([G.pphi(S.sig-m,NC,1) for m in range(NC)],0)
B,W={},{}
for ph in 'LH': x,y,q=S.pts[ph]; B[ph]=G.bmat(S,ph,x,y)[0]; W[ph]=np.tile(q,2)
g=Z.T @ sum(rh[p]*(B[p].T @ (B[p].multiply(W[p][:,None]).tocsr() @ Z)) for p in B)
ld=lambda t:sum(rh[p]*(B[p].T @ (W[p]*t[p])) for p in B)
cv={ph:S.curve_vel_matrix(ph,'N') for ph in 'LH'}; ct={ph:S.curve_vel_matrix(ph,'T') for ph in 'LH'}
Bp=np.linalg.pinv(op.B,rcond=1e-13)
sgn=1. if float((w*((S.Xc-ctr)*S.Nv).sum(1)).sum())>0 else -1.
def Kst(vL,vH):  # 曲線の点での (v.N, v.X') -> 係数
    n=wl*vL[0]+(1-wl)*vH[0]; t=wl*vL[1]+(1-wl)*vH[1]
    return Bp @ np.r_[(Phi*w) @ n,w @ t,np.zeros(NC)]
def Q(c):
    d=np.stack([Phi.T @ c[0::2],Phi.T @ c[1::2]],1); dp=np.stack([dPhi.T @ c[0::2],dPhi.T @ c[1::2]],1)
    full=float(np.sqrt(w @ ((dp**2).sum(1)/sp)))
    th=np.arctan2(S.Xc[:,1]-ctr[1],S.Xc[:,0]-ctr[0]); L=2*np.pi*Rm; vn=(d*S.Nv).sum(1)/sp
    m=np.arange(-4,5); a_=np.array([(w*sp) @ (vn*np.exp(-1j*k*th))/L for k in m]); low=float(np.sqrt(L*np.sum((m/Rm)**2*abs(a_)**2)))
    nh=S.Nv/sp[:,None]; tt=S.Xp/sp[:,None]
    dvn=(dp*nh).sum(1)/sp+(d*tt).sum(1)/Rm
    return full,float(np.sqrt(w @ (sp*dvn**2))),low
def atc(f):
    X,Y=S.Xc.T; o=[]
    for ph in 'LH': u=f(ph,X,Y); o.append((u[0]*S.Nv[:,0]+u[1]*S.Nv[:,1],u[0]*S.Xp[:,0]+u[1]*S.Xp[:,1]))
    return o
out=dict(N=N,NC=NC,off=off,rho=RH,eps=eps,a=a)
for nm in os.environ.get('FL','j,jv,w,wb').split(','):
    f=F[nm]; t={ph:np.concatenate([np.asarray(z) for z in f(ph,*S.pts[ph][:2])]) for ph in 'LH'}
    y,_=G.solve(g,Z,lambda q:ld({p:t[p]-B[p] @ q for p in B}),np.zeros(S.ndof),5)
    nrm=float(np.sqrt(sum(rh[p]*(W[p] @ (t[p]-B[p] @ y)**2) for p in B)))
    e=atc(f); k_=Kst(*[(e[i][0]-cv[ph] @ y,e[i][1]-ct[ph] @ y) for i,ph in enumerate('LH')]); out[nm]=(nrm,)+Q(k_)
if os.environ.get('TOOL'):
    k0=Kst(*atc(F['const'])); out['transl']=float(max(abs(k0[0::2]-1).max(),abs(k0[1::2]-.5).max()))
    v=Z @ np.random.default_rng(0).standard_normal(Z.shape[1]); t={p:B[p] @ v for p in B}; y,_=G.solve(g,Z,lambda q:ld({p:t[p]-B[p] @ q for p in B}),np.zeros(S.ndof),5); out['Zinv']=float(np.sqrt(sum(W[p] @ (t[p]-B[p] @ y)**2 for p in B)/sum(W[p] @ t[p]**2 for p in B)))
    c=Kst(*atc(f0)); d=np.stack([Phi.T @ c[0::2],Phi.T @ c[1::2]],1); nh=S.Nv/sp[:,None]; u=f0('L',*S.Xc.T); out['Kf0']=float(np.sqrt((w*sp) @ ((d[:,0]-u[0])*nh[:,0]+(d[:,1]-u[1])*nh[:,1])**2))
out['secs']=round(time.time()-t0,1); import resource; out['MB']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024; print(json.dumps(out),flush=True)
