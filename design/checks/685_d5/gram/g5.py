from g2 import *
import sys,time
def sup(M): return max(abs(z) for z in M)
# (d)
C0=Fm(T0,mp.mpf(0)); idx=[0,1,2,3]; sub=lambda M:mp.matrix([[M[i,q].real for q in range(12)] for i in idx])
c0=sub(C0); D=mp.diag(W); Gi=(c0*D*c0.T)**-1; wv=mp.matrix(W)
dep=[max(abs((mp.matrix([[C0[j,q].real for q in range(12)]])*D*c0.T*Gi*c0-mp.matrix([[C0[j,q].real for q in range(12)]]))[0,q]) for q in range(12)) for j in (4,5)]
print('(d) dependent products residual',[mp.nstr(z,2) for z in dep])
for ds in ('0.2','0.05','0.01'):
    d=mp.mpf(ds); cd=sub(Fm(tab(d),mp.mpf(0))); w=wv.copy(); lo=hi=mp.mpf(1); n=int(round(20/float(d))); one=None
    K=D*c0.T*Gi
    for k in range(n):
        w=wv+K*(cd*w-c0*wv); r=[w[q]/W[q] for q in range(12)]; lo=min(lo,min(r)); hi=max(hi,max(r))
        if k==0: one=max(abs(x-1) for x in r)
    print('d',ds,'one step %s  after %d steps min %s max %s mass err %s'%(mp.nstr(one,4),n,mp.nstr(lo,6),mp.nstr(hi,6),mp.nstr(abs(sum(w)-1),2)),flush=True)
# (e)
def basis(x,r):
    s=x-mp.mpf(1)/2; b=[(s/(r+1))**k for k in range(11)]
    for l in range(-r+1,r+1):
        y=(x-l)/(r+1); b+=[y**k if y>0 else mp.mpf(0) for k in range(3,11)]
    return b
def local(r):
    X=[(c,q) for c in range(-r,r+1) for q in range(12)]
    V=mp.matrix([basis(G[q]+c,r) for c,q in X]).T; WW=mp.diag([W[q] for c,q in X])
    H=WW*V.T*((V*WW*V.T)**-1); return X,H
def Lmat(r,H,X,d,t,typ):
    M=mp.eye(12)*(1 if typ=='I' else 0); M=M*mp.mpc(1)
    for a in range(12):
        x=G[a]+d; K=int(mp.floor(x)); b=mp.matrix(basis(x-K,r))
        def add(b,K,sg):
            c=H*b
            for i,(cc,q) in enumerate(X): M[q,a]+=sg*c[i]*mp.expj(-t*(cc+K))   # weight placed in cell cc+K, w_{c,q}=e^{-itc}w_q
        add(b,K,1)
        if typ=='I': add(mp.matrix(basis(G[a],r)),0,-1)
    return M
def gate(M,d,t,Td):
    # functional of w=e_a summed over cells with phase e^{+itc}: use Bloch sums F(x+1)=e^{-it}F(x); placement phase must match
    return sup(Fm(T0,t)*M-Fm(Td,t))
for r in (1,2):
    X,H=local(r); 
    for typ in 'PI':
        for ds in ('0.2','0.05','0.01','0.002'):
            d=mp.mpf(ds); Td=tab(d); o=[]; ga=0
            for t in [mp.mpf(1)/100,mp.mpf(1)/2]+[mp.pi*i/6 for i in range(1,7)]:
                M=Lmat(r,H,X,d,t,typ); ga=max(ga,gate(M,d,t,Td)); o.append((max(abs(z) for z in mp.eig(M,left=False,right=False))**(1/d),float(t)))
            b=max(o); neg=None
            print('(e) r',r,typ,'d',ds,'gate %s growth/cell-1 = %s at %.2f'%(mp.nstr(ga,2),mp.nstr(b[0]-1,4),b[1]),flush=True)
