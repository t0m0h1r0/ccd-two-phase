import os,sys;os.environ['OMP_NUM_THREADS']='1';os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,scipy.linalg as sl
from scipy.interpolate import BSpline
def bs(p): b=BSpline.basis_element(np.arange(p+2),extrapolate=False);return lambda x:np.nan_to_num(b(x))   # 台 [0,p+1]
B2,B3=bs(2),bs(3);gx,gw=np.polynomial.legendre.leggauss(6);gx=(gx+1)/2;gw=gw/2
def lag(t,xs): return np.array([np.prod([(t-b)/(a-b) for b in xs if b!=a]) for a in xs],float)
def sc(p,q,act,full):          # 台は [i,i+p+1]x[j,j+q+1]（セルの番号）。作用する番号と内の番号、結びの行列 E (act x inner)
    A=sorted({(a-s,b-t) for a,b in act for s in range(p+1) for t in range(q+1)});I=sorted({(a-s,b-t) for a,b in full for s in range(p+1) for t in range(q+1)});ia={k:n for n,k in enumerate(A)};ii={k:n for n,k in enumerate(I)}
    Is=set(I);bl=[(a,b) for a,b in I if all((a+s,b+t) in Is for s in range(p+1) for t in range(q+1))];bc=np.array(bl)+[p/2,q/2];E=np.zeros((len(A),len(I)))
    for n,k in enumerate(A):
        if k in ii: E[n,ii[k]]=1;continue
        a,b=bl[int(np.argmin(((bc-k)**2).sum(1)))];X=range(a,a+p+1);Y=range(b,b+q+1);lx=lag(k[0],X);ly=lag(k[1],Y)
        for s,x in enumerate(X):
            for t,y in enumerate(Y): E[n,ii[x,y]]+=lx[s]*ly[t]
    return A,ia,E
def run(N,c,R,tie=1,box=0):
    c=np.array(c)*N;R=R*N;cells=[(a,b) for a in range(N) for b in range(N)];P=[];W=[];act=[];full=[]
    for a,b in cells:
        co=np.array([(a+s,b+t) for s in (0,1) for t in (0,1)],float);d=np.hypot(*(co-c).T);near=np.hypot(*(np.clip(c,[a,b],[a+1,b+1])-c))
        if not box and near>=R: continue
        act.append((a,b))
        if box or d.max()<=R: full.append((a,b));X,Y=np.meshgrid(a+gx,b+gx);w=np.outer(gw,gw)
        else:       # 縦の切片ごとに円と切る。折れる所で x を区切る
            br=[a,a+1]+[v for y in (b,b+1) if abs(y-c[1])<R for s in (1,-1) for v in [c[0]+s*np.sqrt(R*R-(y-c[1])**2)] if a<v<a+1]+[v for v in (c[0]-R,c[0]+R) if a<v<a+1];br=np.unique(br);X=[];Y=[];w=[]
            for l,r in zip(br[:-1],br[1:]):
                for x,wx in zip(l+(r-l)*gx,(r-l)*gw):
                    if abs(x-c[0])>=R: continue
                    H=np.sqrt(R*R-(x-c[0])**2);lo,hi=max(b,c[1]-H),min(b+1,c[1]+H)
                    if hi>lo: X+=[x]*6;Y+=list(lo+(hi-lo)*gx);w+=list(wx*(hi-lo)*gw)
        P.append(np.c_[np.ravel(X),np.ravel(Y)]);W.append(np.ravel(w))
    P=np.concatenate(P);W=np.concatenate(W)
    if not tie: full=act
    sp={'s':sc(3,3,act,full),'x':sc(3,2,act,full),'y':sc(2,3,act,full)};D=sorted({(a-s,b-t) for a,b in act for s in range(3) for t in range(3)});iD={k:n for n,k in enumerate(D)}
    nx,ny=len(sp['x'][0]),len(sp['y'][0]);G=np.zeros((nx+ny,len(sp['s'][0])))   # curl: u=ψ_y, v=-ψ_x。 B3'(y-j)=B2(y-j)-B2(y-j-1)
    for (i,j),n in sp['s'][1].items():
        for k,s,o in (((i,j),1,'x'),((i,j+1),-1,'x'),((i,j),-1,'y'),((i+1,j),1,'y')):
            m=sp[o][1].get(k)
            if m is not None: G[m+(nx if o=='y' else 0),n]+=s
    Dv=np.zeros((len(D),nx+ny))
    for o,off,st in (('x',0,(1,0)),('y',nx,(0,1))):
        for (i,j),n in sp[o][1].items():
            for k,s in (((i,j),1),((i+st[0],j+st[1]),-1)):
                if k in iD: Dv[iD[k],n+off]+=s
    Z=G@sp['s'][2];Wm=np.c_[Z,sl.block_diag(sp['x'][2],sp['y'][2])]
    ev=lambda A,p,q:np.array([{2:B2,3:B3}[p](P[:,0]-i)*{2:B2,3:B3}[q](P[:,1]-j) for i,j in A]).T*np.sqrt(W)[:,None]
    Ux,Uy,Q=ev(sp['x'][0],3,2),ev(sp['y'][0],2,3),ev(D,2,2)
    val=lambda M:np.r_[Ux@M[:nx],Uy@M[nx:]]
    def orth(M,tol=1e-9): U_,s,V_=np.linalg.svd(M,full_matrices=False);k=s>tol*s[0];return k.sum(),s[k][-1]/s[0],(s[~k][0]/s[0] if (~k).any() else 0),V_[k].T/s[k]
    VZ,VW=val(Z),val(Wm);rz,a1,a2,cz=orth(VZ);rw,b1,b2,cw=orth(VW);qz=VZ@cz;qw=VW@cw
    # W の中で Z に直交する部分
    M=qz.T@qw;_,s,V_=np.linalg.svd(M,full_matrices=True);T=V_[rz:].T;d=np.linalg.svd(Q@(Dv@(Wm@(cw@T))),compute_uv=False)
    return rw,rz,(d<1e-7).sum(),d[d>=1e-7].min(),d[:0],s[:rz].min(),(a1,a2,b1,b2),d.min(),abs(Dv@G)[[n for n,(i,j) in enumerate(D) if (i,j) in set(act)]].max()
if __name__=='__main__':
    r=run(6,(.5,.5),1.,0,1);print('道具 箱 結びなし: dim W %d Z %d 余り %d β %.3f ZはWの中 %.6f div curl %.0e'%(r[0],r[1],r[2],r[3],r[5],r[8]))
    if '--tools' in sys.argv: sys.exit()
    for N in (8,12,16):
        for lab in ('帽子','節点'):
            o=[]
            for e in (1e-1,1e-2,1e-3,1e-4,1e-5):
                R0=.3125 if N==16 else (.375 if N==8 else 1/3)
                if lab=='帽子': c,R=(.5,.5),R0+e/N
                else: c=(.5131,.4873);nd=np.array([round(.76*N)/N,round(.7*N)/N]);R=np.hypot(*(nd-c))+e/N
                o.append(run(N,c,R))
            b=[q[3] for q in o];print(N,lab,'dim W/Z',[(int(q[0]),int(q[1])) for q in o],'余り',[int(q[2]) for q in o],'β(0 を除く)',['%.3f'%x for x in b],'比 %.2f'%(max(b)/min(b)),'一番小さい値',['%.0e'%q[7] for q in o],'階数の隙間 %.0e/%.0e'%(min(q[6][2] for q in o),max(q[6][3] for q in o)),flush=True)
