import sys; sys.path.insert(0,"EXT_A/scratch-ba"); sys.dont_write_bytecode=True
import numpy as np; from ba import S1
n=40; q=12; g,w=np.polynomial.legendre.leggauss(q); g=(g+1)/2; w=w/2; R=np.random.default_rng(3)
# half cells so that the half-shifted basis is polynomial on each piece
e=np.arange(2*n)/2; t=(e[:,None]+g/2).ravel(); W=np.tile(w/2,2*n)
def ph(x,d=0):    # phi~(x), non periodic
    x=np.asarray(x,float); j=np.floor(x).astype(int); V=S1(x-j,d); o=np.zeros_like(x)
    for a in range(6): o=np.where(j==-(a-2),V[...,a],o)
    return o
per=lambda m,x,d=0: ph((x-m+n/2)%n-n/2,d)
Phi=np.array([per(m,t) for m in range(n)]); Mu=np.array([per(m+.5,t) for m in range(n)]); dMu=np.array([per(m+.5,t,1) for m in range(n)])
fun=lambda c,x: sum(c[k,0]*np.cos(2*np.pi*k*x/n)+c[k,1]*np.sin(2*np.pi*k*x/n) for k in range(len(c)))
def project(f,B): c=np.linalg.solve((B*W)@B.T,(B*W)@f); return f-c@B
def G(gv,s):      # lift around s
    j=int(np.floor(s)); x=(t-s+n/2)%n-n/2+s; S=sum(ph(x-m) for m in range(j-8,j)); S=np.where(x<j-5,1.0,S); a=(x<s)
    # exact split of the cell of s: g on [cell start, s] by its interpolant
    K=np.where(a,1.0,0.0)-S; c=int(np.floor((s%n)*2)); i=slice(c*q,(c+1)*q); P=np.polynomial.legendre.Legendre.fit(t[i],gv[i],q-1,domain=[c/2,(c+1)/2]).integ(); v=(W*gv*-S).sum()+(W*gv*(x<np.floor(s*2)/2)).sum()+P(s%n)-P(c/2); return v,x[(np.abs(K)>1e-13)]
f=fun(R.normal(size=(25,2)),t); f0=project(f,Phi); print("moments",abs((Phi*W)@f0).max())
s=np.linspace(0,n,801)[:-1]+.013; V=np.array([G(f0,a)[0] for a in s]); sup=[(G(f0,a)[1].min()-np.floor(a),G(f0,a)[1].max()-np.floor(a)) for a in s[::37]]; print("K1 support rel. to j",min(a for a,b in sup),max(b for a,b in sup))
cum=lambda a:(lambda c:(W*f0*(t<c/2)).sum()+np.polynomial.legendre.Legendre.fit(t[c*q:(c+1)*q],f0[c*q:(c+1)*q],q-1,domain=[c/2,(c+1)/2]).integ()(a)-np.polynomial.legendre.Legendre.fit(t[c*q:(c+1)*q],f0[c*q:(c+1)*q],q-1,domain=[c/2,(c+1)/2]).integ()(c/2))(int(a*2))
C=np.array([cum(a) for a in s]); d=V-C; print("K2 G - plain primitive: spread",np.ptp(d),"wrap",abs((W*f0).sum()))
in_=(t>20)&(t<30); B=np.array([np.where(in_,np.sin(np.pi*k*(t-20)/10)*(t-20)**2*(30-t)**2/600,0) for k in range(1,31)]); M=(Phi*W)@B.T; u=np.linalg.svd(M)[2][-1]; p=u@B; print("perturbation moments",abs((Phi*W)@p).max(),"size",abs(p).max())
near=[a for a in s if a<15]; f1=f0+p; mean=lambda gv: (lambda c: c-(W*c).sum()/n)(np.concatenate([[0],np.cumsum((gv*W))])[:-1])
print("K2 far change of G on [0,15]",max(abs(G(f1,a)[0]-G(f0,a)[0]) for a in near[::7]),"on [20,30]",max(abs(G(f1,a)[0]-G(f0,a)[0]) for a in s[(s>20)&(s<30)][::7]),"control (mean-free primitive) on [0,15]",abs(mean(f1)-mean(f0))[t<15].max())
J=[abs(G(f,k-1e-9)[0]-G(f,k+1e-9)[0]) for k in range(1,6)]; print("K4 jumps without moments 0",max(J),"with",max(abs(G(f0,k-1e-9)[0]-G(f0,k+1e-9)[0]) for k in range(1,6)))
z=fun(R.normal(size=(25,2)),t); z=project(z,dMu[:-1]); Cj=[]
for j in range(n):
    x=(t-j+n/2)%n-n/2+j; kap=-sum(ph(x-m-.5,1) for m in range(j-8,j)); kap=np.where((x<j-3)|(x>j+3.5),0,kap); Cj.append(((W*kap*z).sum(),(W*kap).sum()))
Cj=np.array(Cj); print("K3 C_j spread",np.ptp(Cj[:,0]),"value",Cj[0,0],"int kappa",Cj[:,1].min(),Cj[:,1].max(),"mean of [psi]",(W*z).sum()/n)
