import os,sys;os.environ['OMP_NUM_THREADS']='1';os.environ['OPENBLAS_NUM_THREADS']='1'
sys.path.insert(0,'../m3')
import numpy as np;from m3 import mesh
N=8;h=1/N;c=np.array([.5131,.4873]);nd=np.array([round(.69*N)/N,round(.66*N)/N])
def run(e,seed,mode):
    R=np.hypot(*(nd-c))+e*h;_,X,P,arcs,key=mesh(N,*c,R);rng=np.random.default_rng(seed);E={}
    for k,q in enumerate(P):
        for i in range(len(q)): a,b=q[i],q[(i+1)%len(q)];E.setdefault(frozenset((a,b)),[]).append((k,1 if a<b else -1))
    ed=list(E);L=np.array([np.hypot(*np.subtract(*X[list(x)])) for x in ed]);B=np.zeros((len(P),len(ed)))
    for j,x in enumerate(ed):
        for k,s in E[x]: B[k,j]=s
    inn=np.array([np.hypot(*(X[q].mean(0)-c))<R and all(np.hypot(*(X[i]-c))<R+1e-9 for i in q) for q in P]);ar=np.array([.5*abs(np.dot(X[q][:,0],np.roll(X[q][:,1],-1))-np.dot(X[q][:,1],np.roll(X[q][:,0],-1))) for q in P])
    T=min((k for k in range(len(P)) if inn[k] and len(P[k])==3 and min(np.hypot(*(X[i]-nd)) for i in P[k])<1e-12),key=lambda k:ar[k])
    per=np.abs(B)@L;r=per*(2*rng.random(len(P))-1);G0=np.zeros(len(ed));A=np.array([x in arcs for x in ed]);fr=np.ones(len(ed),bool)
    if mode!='A':
        fr=~A;G0[A]=L[A]*(2*rng.random(A.sum())-1);g=[j for j in range(len(ed)) if A[j] and B[T,j]][0]
        if mode in 'BD': G0[g]=h
        j=max(np.where(A)[0],key=lambda j:L[j]);J=B[inn].sum(0);G0[j]+=(r[inn].sum()-(J*G0).sum())/J[j]   # 内側の相の和
    row=np.ones(len(P),bool)
    if mode=='D': row[T]=False;kk=max(np.where(inn)[0],key=lambda k:ar[k]);J=B[inn&row].sum(0);
    M=(B*L)[row][:,fr];y=(r-B@G0)[row];x=np.linalg.lstsq(M/per[row,None],y/per[row],rcond=1e-13)[0];G=G0.copy();G[fr]=L[fr]*x
    s=(np.abs(G)/L)[~A];return s.max(),np.sqrt((s**2).mean()),np.abs((B@G-r)[row]/per[row]).max(),ar[T]/h**2
EP=(1e-1,1e-2,1e-3,1e-4,1e-5)
for m in 'BD':
    for seed in range(5):
        v=np.array([run(e,seed,m) for e in EP]);s=v[:,0]
        print(m,seed,'sup',['%.3g'%x for x in s],'最大/最小 %.2f 傾き'%(s.max()/s.min()),['%.2f'%x for x in -np.diff(np.log10(s))[-2:]],'2乗平均',['%.3g'%x for x in v[:,1]],'残り %.0e'%v[:,2].max(),'T/h² %.0e'%v[-1,3])
