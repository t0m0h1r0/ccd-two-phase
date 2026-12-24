import sys;sys.path.insert(0,'../m6')
from slip import *
# 物質の座標。層の切れ目 = 格子の線 k h + s と、界面 G。薄い層 = 界面のすぐ左の格子の線と G の間
def cut2(N,s,G,d):
    g=((np.arange(N)/N+s)%1);j=int(np.argmin((G-g)%1));t=(G-g[j])%1   # 薄い層の厚さ
    e=np.append(g,G);o=np.argsort(e);gq=g.copy()
    if t<.5/N: gq[j]=G-max(t-d,.5*t) if d>=0 else G-(t-d)          # (Q_min) つきの置き違い
    eq=np.append(gq,G);return e[o],eq[o]
w=lambda a:np.diff(np.append(a,a[0]+1))
def start(a,G):
    W=w(a);k=int(np.argmin(abs(a-G)))-1;C=np.eye(len(a));C[k]=C[k-1];C=np.delete(C,k,1);return C @ np.diag(1/np.sqrt((W[:,None]*C**2).sum(0)))
def amp(N,g,t0,d,T=.25):
    h=1/N;tau=h*h/2;ns=int(round(T/tau));t0*=1.0013;g*=1.00037;G=.5+t0;Y=None;A=1
    a,_=cut2(N,0,G,0);Y=start(a,G)
    for n in range(ns):
        m,mq=cut2(N,-(n+.5)*g,G,d);b,bq=cut2(N,-(n+1)*g,G,d);L=lap(m,h)
        Ym=np.linalg.solve(2*np.diag(w(mq))+tau*L,2*ov(mq,a) @ Y);Y=(2*ov(bq,mq) @ Ym-ov(bq,a) @ Y)/w(bq)[:,None];a=b
        if n%4==0 or n==ns-1: A=max(A,np.linalg.norm(np.sqrt(w(a))[:,None]*Y,2))
    return A
if __name__=='__main__':
    m,mq=cut2(8,0,.5,0),0;a,_=cut2(8,-.01,.53,0);print('道具 重なりの行の和-幅 %.1e、δ=0・g=0 の A %.6f'%(abs(ov(a,a).sum(1)-w(a)).max(),amp(8,0.,.01,0.)))
    for p in (3,4,5):
        pr=[]
        for N in (8,16,32):
            h=1/N;D=h**p;o=[]
            for sg in (1,-1):
                for t0 in (.1*D,D,10*D,h**2.5,h*h,.3*h):
                    if t0>=.5*h: continue
                    for g in (0,.1*D,.5*D,D,3*D,.05*h*h,.5*h*h): o.append((amp(N,g,t0,sg*D),sg,'t0/δ %.2g'%(t0/D),'g/δ %.2g'%(g/D)))
            x=max(o);pr.append(x[0]);print('G3 p',p,'N',N,'A %.3f'%x[0],x[1:],flush=True)
        print('   倍ごとの比 %.2f %.2f'%(pr[1]/pr[0],pr[2]/pr[1]))
