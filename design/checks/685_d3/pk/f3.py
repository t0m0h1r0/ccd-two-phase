from m import *
def lam(R,m,dl):
    N=2*R+6; nid=lambda a,b:(a+R+2)*N+(b+R+2)
    n=N*N; T=lambda c:[nid(c[0]+a-2,c[1]+b-2) for a in range(6) for b in range(6)]
    ex=[(p,q) for p in range(m+1) for q in range(m+1-p)]; P=lambda x,y:np.stack([(x-.5)**p*(y-.5)**q for p,q in ex],1)
    gx=np.repeat(g6,6);gy=np.tile(g6,6);sw=np.sqrt(np.repeat(w6,6)*np.tile(w6,6)); I=np.eye(36)
    A=[];Q=[]
    for i in range(-R,R+1):
        for k in range(-R,R+1):
            u,v=cells_rows(I,i+gx,k+gy,i,k); Z=np.zeros((72,n)); Z[:,T((i,k))]=np.vstack([u,v])*np.tile(sw,2)[:,None]; A.append(Z)
            p=P(i+gx,k+gy)*sw[:,None]; Q.append(np.block([[p,0*p],[0*p,p]]))
    A=np.vstack(A);Q=np.vstack(Q); co=np.linalg.lstsq(Q,A,rcond=None)[0]; G=A-Q@co
    U_,S,Vt=np.linalg.svd(G,full_matrices=False); r=(S>S[0]*1e-10).sum(); X=Vt[:r].T/S[:r]; nu=Vt[r:].T
    Num=np.zeros((n,n)); reg=[]
    for ax in (0,1):
        if dl[ax]<=0: continue
        for g,w in zip(g4,w4):
            f=1+dl[ax]*g; lo=dl[1-ax] if ax==0 else dl[0]; s_=lo+(1-lo)*g16; W=dl[ax]*w*(1-lo)*w16
            reg.append((((1,0),f+0*g16,s_,W) if ax==0 else ((0,1),s_,f+0*g16,W)))
    for nb,x,y,w in reg:
        a=np.zeros((2,len(x),n));b=np.zeros((2,len(x),n)); a[:,:,T(nb)]=np.array(cells_rows(I,x,y,*nb)); b[:,:,T((0,0))]=np.array(cells_rows(I,x,y,0,0)); p=P(x,y); q=len(ex)
        for c in (0,1):
            pc=p@co[c*q:(c+1)*q]; r1=a[c]-pc;r2=b[c]-pc; F=((r1-r2).T*w)@(r1+r2); Num+=(F+F.T)/2
    return np.linalg.eigvalsh(X.T@Num@X)[-1]/max(dl)**3, np.linalg.norm(Num@nu)/np.linalg.norm(Num), n-r
for m in (2,3):
    for dl in ((.004,0),(.002,0),(.004,.004)):
        print('m',m,dl,' '.join('R%d lam %.2e sum %.2e (leak %.0e null %d)'%(R,z[0],z[0]*(2*R+1)**2,z[1],z[2]) for R in (1,2,3,5) for z in [lam(R,m,dl)]),flush=True)
