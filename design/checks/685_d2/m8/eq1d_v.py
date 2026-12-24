from seam1d import *
import seam1d as s1
def cutE(N,s,G,d):
    e,_=cut2(N,s,G,0.);return e,e       # (Q_=): 読む重みを厳密な面積に合わせる。1 次元では同じ点の並びの切り替え
def grow(eq,N=16):
    h=1/N;tau=h*h/2;t=h**8;t0=t;G=.5;Y=None;A=1
    def cfg(t): g=np.arange(N)/N;o=np.sort(np.append(g[g!=.5],[G-t,G]));return o
    a=cfg(t);Y=np.diag(w(a)**-.5);k=int(np.argmin(abs(a-(G-t))))
    while t*1.9<h*h:
        tn=t*1.9;m=cfg((t+tn)/2);b=cfg(tn);f=lambda T:cfg(max(T-1.,.5*T) if not eq else T)  # Q_min: 見えない育ちは半分まで
        mq=cfg(max(t,.5*(t+tn)/2)) if not eq else m;bq=cfg(max(t,.5*tn)) if not eq else b;L=lap(m,h)
        Ym=np.linalg.solve(2*np.diag(w(mq))+tau*L,2*ov(mq,a)@Y);Y=(2*ov(bq,mq)@Ym-ov(bq,a)@Y)/w(bq)[:,None];a=b;t=tn
        A=max(A,np.linalg.norm(np.sqrt(w(a))[:,None]*Y,2))
    return A,t/t0
for eq in (0,1): A,r=grow(eq);print('K1','(Q_=)' if eq else '(Q_min)','A² %.6g 厚さの比 %.4g 商 %.3g A-1 %.1e'%(A*A,r,A*A/r,A-1),flush=True)
