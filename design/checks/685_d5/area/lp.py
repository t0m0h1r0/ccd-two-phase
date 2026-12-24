import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,hstack,csr_matrix,vstack
def clip(P,n,s,sg):
    out=[]; m=len(P)
    for i in range(m):
        a,b=P[i],P[(i+1)%m]; da,db=sg*(a@n-s),sg*(b@n-s)
        if da>=0: out.append(a)
        if da*db<0: out.append(a+(b-a)*da/(da-db))
    return np.array(out) if len(out)>2 else None
def ar(P): Q=P-P[0]; x,y=Q.T; return .5*abs(np.dot(x,np.roll(y,-1))-np.dot(y,np.roll(x,-1)))
def mesh(al,e,N=5):
    n=np.array([np.cos(al),np.sin(al)]); s=n @ np.array([2.,2.])+e; K=[];F=[];cut={}
    for i in range(N):
        for j in range(N):
            S=np.array([[i,j],[i+1,j],[i+1,j+1],[i,j+1]],float)
            for sg in (1,-1):
                P=clip(S,n,s,sg)
                if P is not None and ar(P)>0: cut[i,j,sg]=len(K); K.append(ar(P))
            if (i,j,1) in cut and (i,j,-1) in cut:
                P=clip(S,n,s,1); on=[p for p in P if abs(p@n-s)<1e-13]; L=max(np.linalg.norm(p-q) for p in on for q in on); F.append((cut[i,j,1],cut[i,j,-1],L))
    for i in range(N):
        for j in range(N):
            for (i2,j2,a,b) in ((i+1,j,(i+1,j),(i+1,j+1)),(i,j+1,(i,j+1),(i+1,j+1))):
                if i2>=N or j2>=N: continue
                a,b=np.array(a,float),np.array(b,float); da,db=a@n-s,b@n-s
                for sg in (1,-1):
                    p,q=sg*da,sg*db; L=1. if p>=0 and q>=0 else 0. if p<=0 and q<=0 else max(p,q)/abs(p-q)
                    if L>0 and (i,j,sg) in cut and (i2,j2,sg) in cut: F.append((cut[i,j,sg],cut[i2,j2,sg],L))
    return np.array(K),F
def tstar(K,F,r):
    m,nf=len(K),len(F); L=np.array([f[2] for f in F]); sc=np.maximum(K,1e-300)
    # unknown traction x_f=F_f/l_f ; row scaled by the piece perimeter
    per=np.zeros(m); 
    for a,b,l in F: per[a]+=l; per[b]+=l
    A=coo_matrix((np.r_[L,-L],(np.r_[[f[0] for f in F],[f[1] for f in F]],np.r_[range(nf),range(nf)])),shape=(m,nf)).tocsr()
    D=csr_matrix((1/per,(range(m),range(m))),shape=(m,m)); Ae=hstack([D@A,csr_matrix((m,1))]); I=csr_matrix(np.eye(nf)); o=csr_matrix(-np.ones((nf,1)))
    R=linprog(np.r_[np.zeros(nf),1],A_ub=vstack([hstack([I,o]),hstack([-I,o])]),b_ub=np.zeros(2*nf),A_eq=Ae[:-1],b_eq=(r/per)[:-1],bounds=[(None,None)]*nf+[(0,None)],method='highs')
    assert R.status==0,R.message; assert abs(A@R.x[:nf]-r).max()<1e-7; return R.fun
if __name__=='__main__':
    for al in (30,0,45):
        o=[]
        for e in (1e-1,1e-2,1e-3,1e-4,1e-5,1e-6):
            K,F=mesh(np.deg2rad(al),e); assert abs(K.sum()-25)<1e-9; g=np.random.default_rng(5); ts=[]
            for _ in range(12):
                f=g.uniform(-1,1,60)[:len(K)]; f=f-(f@K)/25; ts.append(tstar(K,F,f*K))
            r=-.01*K/(25-K.min()); r[K.argmin()]=.01; o.append(max(ts)); print('angle',al,'e %.0e'%e,'pieces',len(K),'min area %.1e min face %.1e'%(K.min(),min(f[2] for f in F)),'t* max %.3f mean %.3f'%(max(ts),np.mean(ts)),'control %.3g'%tstar(K,F,r),flush=True)
        print('  max/min over e %.3f'%(max(o)/min(o)))
