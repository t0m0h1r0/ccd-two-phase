import numpy as np
def cuts(N,s,G): return np.unique(np.round(np.concatenate([[(k+s*N)%N/N for k in range(N)],[G]]),15))
def ov(a,b): # a,b: 切れ目（周期）。層 i = [a_i,a_{i+1}]
    A=np.append(a,a[0]+1);B=np.append(b,b[0]+1);M=np.zeros((len(a),len(b)))
    for sh in (-1,0,1): M+=np.maximum(0,np.minimum(A[1:,None],B[None,1:]+sh)-np.maximum(A[:-1,None],B[None,:-1]+sh))
    return M
def lap(a,h): n=len(a);D=np.eye(n)-np.roll(np.eye(n),-1,1);return D.T@D/h
def run(N,V,e0,T):
    h=1/N;tau=h*h/2;ns=int(round(T/tau));G=e0*h;w=lambda a:np.diff(np.append(a,a[0]+1))   # 層 [0,G] が薄い
    a=cuts(N,0,G);W0=w(a);Y=np.diag(W0**-.5);J=Jm=Js=0
    for n in range(ns):
        s=-V*tau
        m=cuts(N,(n+.5)*s,G);b=cuts(N,(n+1)*s,G);L=lap(m,h);wm=w(m)
        Ym=np.linalg.solve(2*np.diag(wm)+tau*L,2*ov(m,a)@Y);Yb=(2*ov(b,m)@Ym-ov(b,a)@Y)/w(b)[:,None]
        Lb=lap(b,h);J=J+tau*Yb.T@Lb@Yb;Jm=Jm+tau*Ym.T@L@Ym
        th=w(b)<.1*h
        if th.any():
            D=Yb-np.roll(Yb,-1,0);t=th|np.roll(th,-1);Js=Js+tau/h*D[t].T@D[t]
        a,Y=b,Yb
    q=lambda X:np.linalg.eigvalsh(X)[-1] if np.ndim(X) else 0.
    return q(J),q(Jm),q(Js),max(np.linalg.norm(np.sqrt(w(a))[:,None]*Y,2),0)
if __name__=='__main__':
    print('S1 止まった界面 N=16');p=None
    for e in (.3,.1,.03,.01,.003,.001):
        r=run(16,0.,e,.5);print('eps %g J %.3e J段 %.3f'%(e,r[0],r[1]),'' if p is None else '傾き %.2f'%(np.log(r[0]/p[1])/np.log(e/p[0])),flush=True);p=(e,r[0])
    print('S2・S4 V=1 始め .5h')
    for N in (8,16,32,64): r=run(N,1.,.5,.5);print('N',N,'J %.3f J段 %.3f 薄い層の分 %.3f 終わりのノルム %.3f'%r,flush=True)
    print('S3 V=1 始めの厚さを振る')
    for N in (8,16,32,64):
        o=[(run(N,1.,e,3/N)[0],e) for e in (1e-3,3e-3,1e-2,3e-2,.1,.2,.3,.5)];print('N',N,'最大 J %.2f 始め %g'%max(o),['%.2f'%x[0] for x in o],flush=True)
