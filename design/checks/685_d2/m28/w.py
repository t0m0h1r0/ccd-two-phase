import sys;sys.dont_write_bytecode=True;sys.path.insert(0,"EXT_A/scratch-ba")
import numpy as np
from ba import S1
g,wg=np.polynomial.legendre.leggauss(12);g=(g+1)/2;wg=wg/2
bw=np.array([1/np.prod(g[i]-np.delete(g,i)) for i in range(12)])
def lag(s):
    d=s[:,None]-g;z=np.abs(d)<1e-15;d[z]=1;L=bw/d;L/=L.sum(1,keepdims=True);r=z.any(1);L[r]=z[r];return L
def basis(P,N):   # 点ごとの (u,v) の 36 個の係数と番号
    X=(P%1.)*N;J=np.minimum(np.floor(X).astype(int),N-1);s=X-J
    a0,a1=S1(s[:,0],0),S1(s[:,0],1);b0,b1=S1(s[:,1],0),S1(s[:,1],1)
    U=(a0[:,:,None]*b1[:,None,:]).reshape(len(P),36)*N;V=-(a1[:,:,None]*b0[:,None,:]).reshape(len(P),36)*N
    k=np.arange(6)-2;I=(((J[:,0,None]+k)%N)[:,:,None]*N+((J[:,1,None]+k)%N)[:,None,:]).reshape(len(P),36)
    return U,V,I,J,s
def gram(P,m,N,B=None):
    U,V,I,_,_=B or basis(P,N);G=np.zeros((N*N,N*N))
    for c in range(0,len(P),20000):
        q=slice(c,c+20000);E=np.einsum('i,ia,ib->iab',m[q],U[q],U[q])+np.einsum('i,ia,ib->iab',m[q],V[q],V[q])
        np.add.at(G,(I[q][:,:,None],I[q][:,None,:]),E)
    return G
def lin(P,m,N,f,B=None):
    U,V,I,_,_=B or basis(P,N);r=np.zeros(N*N);np.add.at(r,I,(m*f[0])[:,None]*U+(m*f[1])[:,None]*V);return r
K=2*np.pi
psi=lambda x,y:(np.sin(K*x)+.3*np.sin(2*K*x+.7))*(np.sin(K*y)+.25*np.cos(2*K*y+.4))/K
smooth=lambda P:(np.cos(K*P[:,1]+.3)+.4*np.sin(K*P[:,0]),np.sin(K*P[:,0]+K*P[:,1]))
def run(N,ctrl=False):
    h=1/N;n=np.arange(N)*h;c=psi(n[:,None],n[None]).ravel()
    t=(np.arange(N)[:,None]+g).ravel()*h;W=np.tile(wg,N)*h
    X=np.stack(np.meshgrid(t,t,indexing='ij'),-1).reshape(-1,2);w0=np.outer(W,W).ravel()
    vel=lambda P:(lambda b:np.stack([(b[0]*c[b[2]]).sum(1),(b[1]*c[b[2]]).sum(1)],1))(basis(P,N))
    um=np.abs(vel(X)).max();tau=.5*h*h/um;ns=int(round(.25/um/tau));m=w0.copy()
    M=X+0
    for _ in range(60):
        Mn=X+tau/2*vel(M);e=np.abs(Mn-M).max();M=Mn
        if e<1e-16:break
    Y=X+tau*vel(M);BX=basis(X,N);BY=basis(Y,N);G0=gram(X,w0,N,BX);sc=np.abs(G0).max();one=(np.ones(len(X)),np.zeros(len(X)));two=one[::-1]
    J,s=BY[3],BY[4];Lx,Ly=lag(s[:,0]),lag(s[:,1])
    ix=(12*J[:,0,None]+np.arange(12));iy=(12*J[:,1,None]+np.arange(12))
    def move(m):
        r=np.zeros((12*N,12*N));np.add.at(r,(ix[:,:,None],iy[:,None,:]),m[:,None,None]*Lx[:,:,None]*Ly[:,None,:]);return r.ravel()
    D=lambda a,b:max(np.abs(lin(Y,a,N,o,BY)-lin(X,b,N,o,BX)).max() for o in (one,two))/(np.abs(BX[0]).max()*h*h)
    print('N',N,'歩',ns,'d/h %.3f'%(tau*um/h),'対照 Gauss：D %.2e N %.2e'%(D(w0,w0),np.abs(gram(Y,w0,N,BY)-G0).max()/sc),flush=True)
    Dm=0
    for i in range(ns):
        mn=move(m)
        if i in(0,ns//2,ns-1):Dm=max(Dm,D(m,mn),np.abs(gram(Y,m,N,BY)-gram(X,mn,N,BX)).max()/sc)
        m=mn
    G=gram(X,m,N,BX);la,Q=np.linalg.eigh(G0);k=la>la[-1]*1e-10;S=Q[:,k]/np.sqrt(la[k])
    ev=np.linalg.eigvalsh(S.T@G@S)-1;r=lin(X,m-w0,N,smooth(X),BX)
    print('  移し替え：D・N の最大 %.2e 質量 %.1e 負の重み %.3f 最小の比 %.2f V の外れ %.2e〜%.2e 整合 %.3e'%(Dm,m.sum()-1,(m<0).mean(),(m/w0).min(),ev[0],ev[-1],np.linalg.norm(S.T@r)),flush=True)
    return max(-ev[0],ev[-1]),np.linalg.norm(S.T@r)
p=None
for N in (8,12,16):
    r=run(N)
    if p:print('  傾き V %.2f 整合 %.2f'%tuple(np.log(np.array(p[1])/r)/np.log(N/p[0])))
    p=(N,r)
