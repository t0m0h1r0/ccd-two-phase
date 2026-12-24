from slip import *
def zint(a,G):  # ∫_層 z、z = ((x-G) mod 1) - .5。層は G をまたがない
    l=np.append(a,a[0]+1);A,B=l[:-1],l[1:];m=((A+B)/2-G)%1-.5;return m*(B-A)
def runz(N,V,e0,T):
    h=1/N;tau=h*h/2;ns=int(round(T/tau));G=e0*h;w=lambda a:np.diff(np.append(a,a[0]+1));a=cuts(N,0,G);Y=np.diag(w(a)**-.5);J=0
    for n in range(ns):
        s=-V*tau;m=cuts(N,(n+.5)*s,G);b=cuts(N,(n+1)*s,G);wm=w(m)
        Ym=np.linalg.solve(2*np.diag(wm)+tau*lap(m,h),2*ov(m,a)@Y);Yb=(2*ov(b,m)@Ym-ov(b,a)@Y)/w(b)[:,None]
        r=zint(b,G)@Yb-zint(a,G)@Y;J=J+np.outer(r,r)/tau;a,Y=b,Yb
    return np.linalg.eigvalsh(J)[-1]
if __name__=='__main__':
    E=(1e-3,3e-3,1e-2,3e-2,.1,.2,.3,.5)
    for V in (0.,1.):
        p=None
        for N in (8,16,32,64):
            o=[runz(N,V,e,.5 if V==0 and N<64 else 4/N) for e in E];M=max(o);print('V',V,'N',N,'最大 %.3g 最大/最小 %.1f'%(M,M/min(o)),'' if p is None else '傾き %.2f'%np.log2(M/p),['%.3g'%x for x in o],flush=True);p=M
