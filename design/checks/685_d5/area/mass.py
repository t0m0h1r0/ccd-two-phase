import numpy as np
h=1/16; k=2*np.pi
psi=lambda x,y:(np.sin(k*x)*np.sin(k*y)+.4*np.cos(k*(x+2*y))+.7*y*k)/k
def vel(x,y): 
    return np.sin(k*x)*np.cos(k*y)-.8*np.sin(k*(x+2*y))+.7, -(np.cos(k*x)*np.sin(k*y)-.4*np.sin(k*(x+2*y)))
g=np.linspace(0,1,401); X,Y=np.meshgrid(g,g); vmax=np.hypot(*vel(X,Y)).max(); tau=.3*h/vmax
def fwd(x,y,s):
    a,b=x,y
    for _ in range(30): u=vel((x+a)/2,(y+b)/2); a,b=x+s*tau*u[0],y+s*tau*u[1]
    return a,b
def mid(X,Y,s):
    a,b=X,Y
    for _ in range(30): u=vel(a,b); a,b=X-s*tau/2*u[0],Y-s*tau/2*u[1]
    return a,b
n=8000; t=2*np.pi*np.arange(n)/n; x0,y0=.5131+.3*np.cos(t),.4877+.3*np.sin(t); N=16; L=np.arange(N+1)*h
def cross(px,py,L): # convex curve: for each line px=c the interval in py
    qx,qy=np.roll(px,-1),np.roll(py,-1); out=[]
    for c in L:
        i=np.flatnonzero((px-c)*(qx-c)<0); out.append(sorted(py[i]+(qy[i]-py[i])*(c-px[i])/(qx[i]-px[i])) if len(i)==2 else None)
    return out
def fluxes(M,exact=True):
    Fv=np.zeros((N+1,N));Fh=np.zeros((N,N+1));lv=Fv.copy();lh=Fh.copy()
    for s in (np.arange(M)+.5)/M:
        px,py=fwd(x0,y0,s)
        for ax,(A,B,F,l) in enumerate(((px,py,Fv,lv),(py,px,Fh,lh))):
            iv=cross(A,B,L); I=[];e1=[];e2=[]
            for i,v in enumerate(iv):
                if v is None: continue
                lo=np.maximum(L[:-1],v[0]); hi=np.minimum(L[1:],v[1])
                for j in np.flatnonzero(hi>lo): I.append((i,j)); e1.append((L[i],lo[j])); e2.append((L[i],hi[j]))
            I=np.array(I);e1=np.array(e1);e2=np.array(e2)
            def P(e):
                a,b=(e[:,0],e[:,1]) if ax==0 else (e[:,1],e[:,0]); return psi(*(mid(a,b,s) if exact else (a,b)))
            d=tau*(P(e2)-P(e1))*(1 if ax==0 else -1)
            if ax==0: F[I[:,0],I[:,1]]+=d/M; l[I[:,0],I[:,1]]+=(e2-e1)[:,1]/M
            else: F[I[:,1],I[:,0]]+=d/M; l[I[:,1],I[:,0]]+=(e2-e1)[:,1]/M
    return Fv,Fh,lv,lh
def clip(P,a,c,sg):
    d=sg*(P[:,a]-c); Q=np.roll(P,-1,0); e=np.roll(d,-1); o=[]
    for p,q,u,v in zip(P,Q,d,e):
        if u>=0:o.append(p)
        if u*v<0:o.append(p+(q-p)*u/(u-v))
    return np.array(o) if len(o)>2 else np.zeros((0,2))
def areas(px,py):
    A=np.zeros((N,N)); P=np.c_[px,py]
    for i in range(N):
        S=clip(clip(P,0,L[i],1),0,L[i+1],-1) if P[:,0].max()>L[i] and P[:,0].min()<L[i+1] else np.zeros((0,2))
        for j in range(N):
            R=S
            for c,sg in ((L[j],1),(L[j+1],-1)): R=clip(R,1,c,sg) if len(R) else R
            if len(R): Z=R-R[0]; A[i,j]=.5*(Z[:,0]@np.roll(Z[:,1],-1)-Z[:,1]@np.roll(Z[:,0],-1))
    return A
x1,y1=fwd(x0,y0,1.); dA=areas(x1,y1)-areas(x0,y0); u=tau*vmax*h; print('total area change %.1e'%dA.sum(),'max |dA|/(tau v h) %.3f'%(abs(dA).max()/u))
for M in (400,1600):
    Fv,Fh,lv,lh=fluxes(M); r=dA+(Fv[1:]-Fv[:-1])+(Fh[:,1:]-Fh[:,:-1]); print('M',M,'cell residual/(tau v h) %.2e'%(abs(r).max()/u))
Gv,Gh,_,_=fluxes(1600,False); r2=dA+(Gv[1:]-Gv[:-1])+(Gh[:,1:]-Gh[:,:-1]); print('control arrival point %.2e'%(abs(r2).max()/u))
F=np.r_[Fv.ravel(),Fh.ravel()]; l=np.r_[lv.ravel(),lh.ravel()]; w=l>0
e=[]; 
for A,B in ((x1,y1),(y1,x1)):
    m=np.zeros((N+1,N))
    for i,v in enumerate(cross(A,B,L)):
        if v: m[i]=np.clip(np.minimum(L[1:],v[1])-np.maximum(L[:-1],v[0]),0,None)
    e.append(m)
end=np.r_[e[0].ravel(),e[1].T.ravel()]
print('faces',w.sum(),'max |F|/(tau v lbar) %.4f'%(abs(F[w])/l[w]/(tau*vmax)).max(),'min lbar/h %.1e'%(l[w].min()/h))
q=w&(abs(F)>0); rr=abs(F[q])/np.maximum(end[q],1e-300)/(tau*vmax); print('control end length: max %.3g ; faces wet in the step but dry at the end %d ; faces >10: %d'%(rr[end[q]>0].max(),(end[q]==0).sum(),(rr>10).sum()))
