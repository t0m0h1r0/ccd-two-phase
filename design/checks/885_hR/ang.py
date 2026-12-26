import numpy as np, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    exec(open('d45.py').read())
def prep(e):
    d=Dir(e); p,q=e; Q=frozenset(); L=2
    # 局所の番号：節点 n -> (a,t)：a は線に沿う番号。e=(1,1) なら a=n_x。ほかの向きは (a,t) を s=(p x+q y) から
    def at(n): 
        t=-q*n[0]+p*n[1]; s=p*n[0]+q*n[1]   # s = 2a+t とおける（(1,1): x=a,y=a+t -> s=2a+t）
        assert (s-t)%2==0; return (s-t)//2,t
    red={}
    for j in d.js:
        a,t=at(j)
        if t in(-4,-5) and t not in red: red[t]=[(at(n)[0]-a,at(n)[1],v) for n,v in d.red(j,Q).items()]
    rows=[[(*at(n),v) for n,v in r.items()] for j in d.js for r in d.rows(j,Q)]
    return red,rows
TT=list(range(-3,6))
def mats(w,red,rows):
    ck={t:K(t,w).conj() for t in range(-5,6)}
    A=np.array([ck[t] for t in TT])
    for tj,ent in red.items():
        for a,t,v in ent: A[t+3]+=v*np.exp(-2j*np.pi*w*S2*a)*ck[tj]
    T=np.zeros((9,len(rows)),complex)
    for i,r in enumerate(rows):
        for a,t,v in r: T[t+3,i]+=v*np.exp(-2j*np.pi*w*S2*a)
        T[:,i]/=np.sqrt(sum(v*v for _,_,v in r))
    return A/S2**.5,T
def scan(e,n=1501,Om=1/(2*S2)):
    red,rows=prep(e); R=[]
    for w in np.linspace(-Om,Om,2*n+1):
        A,T=mats(w,red,rows); u,s,_=np.linalg.svd(T,full_matrices=False); U=u[:,s>1e-9*s[0]]
        sa=np.linalg.svd(A,compute_uv=False); qa=np.linalg.qr(A)[0]
        rho=np.linalg.svd(U.conj().T @ qa,compute_uv=False)[0]
        c=np.linalg.svd(A-U @ (U.conj().T @ A),compute_uv=False)[-1]
        R.append((w,U.shape[1],sa[-1],sa[0],rho,c,s[U.shape[1]-1]/s[0]))
    return np.array(R)
if __name__=='__main__':
    for e in((1,1),(-1,-1)):
        R=scan(e,400)
        print(e,'行',len(prep(e)[1]),'階数',set(R[:,1]))
        for O in(.2132,.25,.3,.3536):
            q=np.abs(R[:,0])<=O
            print('  |w|<=%.4f 跡だけの下限 %.4f 上 %.4f 余弦の上 %.4f 足した下限 %.4f'%(O,R[q,2].min(),R[q,3].max(),R[q,4].max(),R[q,5].min()), 'min at',R[q][R[q,5].argmin(),0])
