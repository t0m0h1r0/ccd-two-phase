from seam import *
from scipy.interpolate import BSpline
B3=BSpline.basis_element([-2,-1,0,1,2],extrapolate=False);d3=B3.derivative()
f=lambda x:np.nan_to_num(B3(x));df=lambda x:np.nan_to_num(d3(x))
a1,a2=.445948490915965,.091576213509771;BC=np.array([p for a in (a1,a2) for p in ((a,a,1-2*a),(a,1-2*a,a),(1-2*a,a,a))]);BW=np.r_[[.223381589678011]*3,[.109951743655322]*3]
def run(N,e,shift,th=1.):
    R=.25+e/N;m,M,w0=mats(N,.5,.5,R,0);nt=len(m.tri);ar=np.zeros(len(m.P))
    for t in m.tri: ar[t[0]]+=t[2]
    bad=ar<1.01*ar.min();s0=None
    # 頂点の速度（列をそろえた M を重みで割って戻す。列の拡縮は空間を替えない）
    V=np.repeat((M/w0[:,None]).reshape(nt,2,-1)[:,None],6,axis=1).reshape(nt*12,-1)
    X=[];W=[];XQ=[];WQ=[]
    for (k,i,A,c,v) in m.tri:
        fv=m.P[k];Pa,Pb=m.X[fv[i]],m.X[fv[(i+1)%len(fv)]];Pc=3*c-Pa-Pb;x=BC @ np.array([Pa,Pb,Pc]);X.append(x);W.append(A*BW)
        u=np.array([.5,.5])-c;u/=np.linalg.norm(u);XQ.append(x+(shift/N*u if bad[k] else 0));WQ.append(A*BW*(th if bad[k] else 1))
    X,XQ=np.concatenate(X)*N,np.concatenate(XQ)*N;W,WQ=np.concatenate(W),np.concatenate(WQ);r=range(2,N-1)
    def S(X):
        fx=[f(X[:,0]-i) for i in r];gx=[df(X[:,0]-i) for i in r];fy=[f(X[:,1]-i) for i in r];gy=[df(X[:,1]-i) for i in r]
        return np.stack([np.stack([fx[i]*gy[j],-gx[i]*fy[j]],1).ravel() for i in range(len(r)) for j in range(len(r))],1)
    E=np.c_[V,S(X)]*np.sqrt(np.repeat(W,2))[:,None];Q=np.c_[V,S(XQ)]*np.sqrt(np.repeat(WQ,2))[:,None]
    n=np.linalg.norm(E,axis=0);n[n==0]=1;Rr=np.linalg.qr(Q/n,mode='r');B=sl.solve_triangular(Rr,(E/n).T,trans='T').T
    return np.linalg.norm(B,2)**2-1,np.linalg.cond(Rr)
if __name__=='__main__':
    print('道具 ずらし 0: λ-1 %.1e'%run(8,1e-3,0.)[0])
    for N in (8,16):
        E=(1e-2,1e-3,1e-4,1e-5);l=[run(N,e,.3) for e in E];x=[a[0] for a in l]
        print('K3 N',N,'λ-1',['%.2e'%a for a in x],'÷√(t/h)',['%.2f'%(a/e**.5) for a,e in zip(x,E)],'傾き',['%.2f'%np.log10(a/b) for a,b in zip(x,x[1:])],'条件数 %.0e'%max(a[1] for a in l),'対照 θ=1e-6: %.2f'%run(N,1e-3,.3,1e-6)[0],flush=True)
