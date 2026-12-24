import sys,numpy as np,scipy.linalg as sl
from scipy.interpolate import BSpline
B3=BSpline.basis_element([-2,-1,0,1,2],extrapolate=False);dB3=B3.derivative()
b=lambda x:np.nan_to_num(B3(x));db=lambda x:np.nan_to_num(dB3(x))
# 1 セル [0,1]^2 の 4 つの扇、6 点の求積（4 次まで正確）
a1,a2=.445948490915965,.091576213509771;L=[(a,a,1-2*a) for a in (a1,a2)];BC=np.array([p for l in L for p in (l,(l[1],l[2],l[0]),(l[2],l[0],l[1]))]);BW=np.r_[[.223381589678011]*3,[.109951743655322]*3]
cor=np.array([[0,0],[1,0],[1,1],[0,1.]]);c=np.array([.5,.5])
pts=[];wt=[];VG=[]  # VG: 点ごと、4 頂点の流れ関数の curl (4,2)
for i in range(4):
    T=np.array([cor[i],cor[(i+1)%4],c]);G=np.linalg.inv(np.c_[T,np.ones(3)])[:2]  # 勾配 = G @ 値
    W=np.zeros((3,4));W[0,i]=1;W[1,(i+1)%4]=1;W[2]=.25;g=G @ W;curl=np.array([g[1],-g[0]])
    for l,w in zip(BC,BW): pts.append(l @ T);wt.append(w*.25);VG.append(curl.T)
pts=np.array(pts);wt=np.array(wt);VG=np.array(VG);J=[(i,j) for i in range(-1,3) for j in range(-1,3)]
SG=np.array([[[b(p[0]-i)*db(p[1]-j),-db(p[0]-i)*b(p[1]-j)] for i,j in J] for p in pts])
SV=np.array([[b(p[0]-i)*b(p[1]-j) for i,j in J] for p in pts])
def cols(k):
    v=np.einsum('pqc,q->pc',VG,np.exp(1j*cor @ k)).ravel();s=np.einsum('pqc,q->pc',SG,np.exp(1j*np.array(J) @ k)).ravel()
    w=np.sqrt(np.repeat(wt,2));return v*w,s*w
def nrm(k):
    v,s=cols(k);sy=np.prod([(4+2*np.cos(x))/6 for x in k]);a=v/np.linalg.norm(v);d=s/sy-v;d=d/np.linalg.norm(d);return a,d
def Pk(k): Q=sl.orth(np.c_[nrm(k)],rcond=1e-8);assert Q.shape[1]==2;return Q @ Q.conj().T
print('道具 面積 %.1e、分割 1 の curl %.1e、1 次の再現 %.1e'%(wt.sum()-1,abs(VG.sum(1)).max()+abs(SG.sum(1)).max(),abs(np.einsum('pqc,q->pc',SG,np.array(J)[:,0].astype(float))-[0,-1]).max()))
if '--tools' in sys.argv: sys.exit()
g=np.linspace(-np.pi,np.pi,61);m=9
for x in g:
    for y in g:
        if x*x+y*y<1e-12: continue
        a,d=nrm(np.array([x,y]));m=min(m,1-abs(np.vdot(a,d)))
for r in (1e-1,1e-2,1e-3):
    mm=9;D=0
    for t in np.linspace(0,2*np.pi,33):
        k=r*np.array([np.cos(t),np.sin(t)]);a,d=nrm(k);mm=min(mm,1-abs(np.vdot(a,d)))
        for e in np.eye(2): h=r*1e-3;D=max(D,r*np.linalg.norm(Pk(k+h*e)-Pk(k-h*e),2)/(2*h))
    print('E1/E2 |k| %g グラムの最小 %.4f |k|‖∂P‖ %.4f'%(r,mm,D))
print('E1 全部の k の最小 %.4f'%m,flush=True)
# E3
N=24;h=1/N;al=.75;np_=len(wt);nr=2*np_*N*N;vi={(i,j):n for n,(i,j) in enumerate((i,j) for i in range(1,N) for j in range(1,N))};si={(i,j):n for n,(i,j) in enumerate((i,j) for i in range(2,N-1) for j in range(2,N-1))}
MV=np.zeros((nr,len(vi)));MS=np.zeros((nr,len(si)));X=np.zeros((nr//2,2));psV=np.zeros((nr//2,len(vi)));psS=np.zeros((nr//2,len(si)))
lam=np.array([[*l] for _ in range(4) for l in BC]);W4=np.zeros((4*6,4))
for i in range(4):
    for q in range(6): z=lam[6*i+q];W4[6*i+q,i]+=z[0];W4[6*i+q,(i+1)%4]+=z[1];W4[6*i+q]+=z[2]*.25
for x in range(N):
    for y in range(N):
        o=np_*(x*N+y);X[o:o+np_]=(pts+[x,y])*h
        for q in range(4):
            n=vi.get((x+int(cor[q][0]),y+int(cor[q][1])))
            if n is not None: MV[2*o:2*(o+np_),n]=(VG[:,q]/h).ravel();psV[o:o+np_,n]=W4[:,q]
        for q,(i,j) in enumerate(J):
            n=si.get((x+i,y+j))
            if n is not None: MS[2*o:2*(o+np_),n]=(SG[:,q]/h).ravel();psS[o:o+np_,n]=SV[:,q]
sw=np.sqrt(np.tile(np.repeat(wt,2),N*N))*h;x0=np.array([.5,.5]);rng=np.random.default_rng(3)
cs=np.array([(np.sin(np.pi*i*h)*np.sin(np.pi*j*h))**3*(1+np.sin(5*i*h+2*j*h)) for (i,j) in si]);nod=np.array([[sum((4 if a==i else 1)/6*(4 if e==j else 1)/6*cs[si[a,e]] for a in (i-1,i,i+1) for e in (j-1,j,j+1) if (a,e) in si)] for (i,j) in vi])[:,0]
T={'頂点だけ・乱数':(np.zeros(len(si)),rng.standard_normal(len(vi))),'s−I_Vs':(cs,-nod)}
def r(key,full,th):
    a,v=T[key];u=(MS @ a+MV @ v).reshape(-1,2);ps=psS @ a+psV @ v;d=X-x0;s2=(d**2).sum(1)+(th*h)**2;om=s2**al;go=2*al*s2[:,None]**(al-1)*d
    F=om[:,None]*u+np.c_[go[:,1],-go[:,0]]*ps[:,None];sg=np.repeat(s2**(al/2),2)
    A=(np.c_[MS,MV] if full else MV)*(sw/sg)[:,None];y=F.ravel()*sw/sg;A/=np.linalg.norm(A,axis=0)
    # 正規方程式でなく QR（列の軸選び）
    Q,Rr,_=sl.qr(A,mode='economic',pivoting=True,overwrite_a=True);dd=abs(np.diag(Rr));Q=Q[:,:(dd>1e-11*dd[0]).sum()];return np.linalg.norm(y-Q @ (Q.T @ y))/np.linalg.norm(u.ravel()*sw*sg)
for key,full in (('頂点だけ・乱数',0),('s−I_Vs',1)):
    v=[r(key,full,t) for t in (2,4,8)];print('E3',key,'θ/h=2,4,8 →',['%.3f'%x for x in v],'8h/2h %.2f'%(v[2]/v[0]),flush=True)
