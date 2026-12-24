import sys,os;_b=os.path.dirname(os.path.abspath(__file__));sys.path[:0]=[_b+'/../'+k for k in ('m8','m7','m3')];os.chdir(_b+'/../m8')
from eqs import *
d2=B3.derivative(2);g2=lambda x:np.nan_to_num(d2(x));Mod=G['Mod']
def lam(N,cx,cy,R,ctrl=0,parts=0):
    m=Mod(N,cx,cy,R);h=1/N;c0=np.array([cx,cy])
    if min(t[2] for t in m.tri)<=0: return None
    inn=np.array([np.hypot(*(m.X[f].mean(0)-c0))<R and all(np.hypot(*(m.X[i]-c0))<R+1e-9 for i in f) for f in m.P])
    ar=np.zeros(len(m.P))
    for t in m.tri: ar[t[0]]+=t[2]
    full=inn&(ar>h*h*(1-1e-9))
    fc={tuple(np.floor(m.X[m.P[k]].mean(0)*N+1e-9).astype(int)) for k in np.where(full)[0]}
    S=[(i,j) for i in range(-1,N+2) for j in range(-1,N+2) if any((i+a,j+b) in fc for a in range(-2,2) for b in range(-2,2))]
    vs=sorted({q for k in np.where(inn)[0] for q in m.P[k]});vi={q:n for n,q in enumerate(vs)};nv=len(vs);n=nv+len(S)
    Dn=np.zeros((n,n));Gr=np.zeros((n,n));Ma=np.zeros((n,n))
    for (k,i,A,c,v) in m.tri:
        if not inn[k]: continue
        f_=m.P[k];Pa,Pb=m.X[f_[i]],m.X[f_[(i+1)%len(f_)]];x=(BC @ np.array([Pa,Pb,3*c-Pa-Pb]))*N;W=A*BW
        id_=[s for s,(a,b) in enumerate(S) if abs(x[0,0]-a)<2.5 and abs(x[0,1]-b)<2.5];a=np.array([S[s][0] for s in id_]);b=np.array([S[s][1] for s in id_])
        X=x[:,0:1]-a;Y=x[:,1:2]-b;xx=g2(X)*f(Y)/h;yy=f(X)*g2(Y)/h;xy=df(X)*df(Y)/h     # ψ = h φ(x/h)φ(y/h)
        J_=nv+np.array(id_);w=W[:,None]
        Gr[np.ix_(J_,J_)]+=2*xy.T @ (w*xy)+xx.T @ (w*xx)+yy.T @ (w*yy);Dn[np.ix_(J_,J_)]+=2*xy.T @ (w*xy)+.5*(yy-xx).T @ (w*(yy-xx))
        if full[k]:
            jj=np.r_[[vi[q] for q in f_],J_];cv=np.r_[[0]*0];U=np.c_[np.tile(v[0]*h,(6,1)),f(X)*df(Y)];Z=np.c_[np.tile(v[1]*h,(6,1)),-df(X)*f(Y)]
            np.add.at(Ma,np.ix_(jj,jj),U.T @ (w*U)+Z.T @ (w*Z))
    B=(m.B @ m.J).tocsr();Jm=np.zeros((n,n));Jc=np.zeros((n,n))
    for r,t in enumerate(m.ft):
        ks=[t[1]] if t[0]=='f' else [q[0] for q in m.Es[t[1]]]
        if t[0]=='e' and (t[1] in m.arcs or len(ks)==1): continue
        if not all(inn[k] for k in ks): continue
        ro=B[r];jj=np.array([vi[q] for q in ro.indices]);u=ro.data*h;Jm[np.ix_(jj,jj)]+=m.flen[r]/h*np.outer(u,u);Jc[np.ix_(jj,jj)]+=min(ar[k] for k in ks)/h**2*np.outer(u,u)
    num=Gr+Jm;den=Dn+(Jc if ctrl else Jm)+Ma/R**2;T=num+den;d=1/np.sqrt(np.diag(T));T=T*d*d[:,None];num=num*d*d[:,None]
    e,Q=np.linalg.eigh(T);keep=e>1e-9*e[-1];Q=Q[:,keep]/np.sqrt(e[keep]);mu=np.linalg.eigvalsh(Q.T @ num @ Q)[-1]   # num/(num+den)
    gap=e[keep][0]/e[~keep][-1] if (~keep).any() else np.inf
    return mu/(1-mu),(~keep).sum(),gap
if __name__=='__main__':
    r=lam(8,.5,.5,.2625);print('道具 落とした向き（定数と 1 次式で V と S の 1 つずつ = 1+1+2=4 の見込み） %d、固有値の隙間 %.1e'%(r[1],abs(r[2])),flush=True)
    if '--tools' in sys.argv: sys.exit()
    E=(1e-1,1e-2,1e-3,1e-4,1e-5);top={}
    for lab in ('帽子','節点'):
        for N in (8,16,24):
            v=[]
            for e in E:
                if lab=='帽子': a=(.5,.5,.25+e/N)
                else: nd=np.array([round(.69*N)/N,round(.66*N)/N]);D=np.hypot(nd[0]-.5131,nd[1]-.4873);a=(.5131,.4873,D+e/N)
                q=lam(N,*a);v.append(q)
            x=[q[0] for q in v if q];top[lab,N]=max(x);c=lam(N,*a,ctrl=1)
            print(lab,'N',N,'Λ',['%.3f'%q[0] if q else '除' for q in v],'最大/最小 %.3f'%(max(x)/min(x)),'落とした数',[q[1] for q in v if q],'隙間 %.0e'%min(abs(q[2]) for q in v if q),flush=True)
        print('  24/16 %.3f'%(top[lab,24]/top[lab,16]))
    print('L3 対照 帽子 N=8',['%.3g'%lam(8,.5,.5,.25+e/8,ctrl=1)[0] for e in E])
