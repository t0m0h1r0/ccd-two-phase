import numpy as np
def build(N,theta,q=5,local_q=None,scale="h"):
    """own construction from the definition: periodic [0,1), N uniform nodes, one point inserted at x_k+theta*h (k=N/4).
    unknowns (z1,z2)=(h u', h^2 u'') with global h. uniform interior rows: library rows. the 3 nonuniform points
    (inserted and its 2 neighbours): rows from 3-point polynomial exactness (degree q) + normalisation, min-norm."""
    h=1.0/N; k=N//4
    xs=[j*h for j in range(N)]
    if theta is not None: xs.insert(k+1,k*h+theta*h)
    x=np.array(xs); M=len(x)
    A=np.zeros((2*M,2*M)); B=np.zeros((2*M,M))
    def sp(j): return (x[(j+1)%M]-x[j])%1.0
    for j in range(M):
        jm,jp=(j-1)%M,(j+1)%M
        hm=(x[j]-x[jm])%1.0; hp=(x[jp]-x[j])%1.0
        r1,r2=2*j,2*j+1
        if abs(hm-h)<1e-13 and abs(hp-h)<1e-13:
            A[r1,2*j]+=1; A[r1,2*jm]+=7/16; A[r1,2*jp]+=7/16; A[r1,2*jp+1]+=-1/16; A[r1,2*jm+1]+=1/16
            B[r1,jp]+=-15/16; B[r1,jm]+=15/16
            A[r2,2*j+1]+=1; A[r2,2*jm+1]+=-1/8; A[r2,2*jp+1]+=-1/8; A[r2,2*jp]+=9/8; A[r2,2*jm]+=-9/8
            B[r2,jm]+=-3; B[r2,j]+=6; B[r2,jp]+=-3
        else:
            qq=q if local_q is None else local_q
            sc=h if scale=="h" else 1.0
            offs=[-hm,0.0,hp]
            # unknown coefficient vector: [a-,b-,c-, a0,b0,c0, a+,b+,c+]
            rows=[]
            for d in range(qq+1):
                row=[]
                for o in offs:
                    D=o/sc
                    u=D**d; z1=(h/sc)*d*D**(d-1) if d>=1 else 0.0; z2=(h/sc)**2*d*(d-1)*D**(d-2) if d>=2 else 0.0
                    row+= [u,z1,z2]
                rows.append(row)
            C=np.array(rows)
            for which,idx in ((1,4),(2,5)):
                E=np.vstack([C,np.eye(9)[idx]]); rhs=np.zeros(E.shape[0]); rhs[-1]=1.0
                coef=np.linalg.lstsq(E,rhs,rcond=None)[0]
                rr=r1 if which==1 else r2
                for pi,jj in enumerate((jm,j,jp)):
                    B[rr,jj]+=coef[3*pi]; A[rr,2*jj]+=coef[3*pi+1]; A[rr,2*jj+1]+=coef[3*pi+2]
    return x,A,B
if __name__=="__main__":
    N=16
    print("q=5 (all 3 nonuniform points), min-norm; singular values of A")
    for th in (1e-1,1e-2,1e-3,1e-4,1e-5,1e-6):
        x,A,B=build(N,th); s=np.linalg.svd(A,compute_uv=False)[::-1]; Z=-np.linalg.solve(A,B)
        print("theta=%.0e s_min=%.2e s2=%.2e s3=%.2e |Z|=%.2e"%(th,s[0],s[1],s[2],np.linalg.norm(Z,2)))
    print("1-theta:")
    for e in (1e-2,1e-4,1e-6):
        x,A,B=build(N,1-e); s=np.linalg.svd(A,compute_uv=False)[::-1]; print("1-th=%.0e s_min=%.2e s2=%.2e"%(e,s[0],s[1]))
    print("local q=4 at the 3 nonuniform points")
    for th in (1e-1,1e-2,1e-4,1e-6,1-1e-6):
        x,A,B=build(N,th,local_q=4); s=np.linalg.svd(A,compute_uv=False)[::-1]; Z=-np.linalg.solve(A,B)
        print("theta=%.0e s_min=%.2e |Z|=%.2f"%(th,s[0],np.linalg.norm(Z,2)))
