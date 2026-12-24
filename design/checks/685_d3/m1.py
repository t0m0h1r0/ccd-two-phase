import os
os.environ['OMP_NUM_THREADS']='1'
import numpy as np, sys
from scipy.interpolate import BSpline
from numpy.polynomial.legendre import leggauss
gx,gw=leggauss(7); K=4
class Space:
    """相ごとの 4 次 B-spline（ψ の 5 次の微分）＋内の 5 係数からの延長＋ x=c での連続"""
    def __init__(s,h,sh,c):
        s.h=h;s.sh=sh;s.c=c;s.E=[];s.kn=[]
        for a,b in ((-1.,c),(c,1.)):
            i0=int(np.floor((a-sh)/h))-2; i1=int(np.ceil((b-sh)/h))+2
            idx=np.arange(i0-K,i1+K+1); t=sh+h*idx; n=len(t)-K-1
            tol=1e-9*h*0
            full=np.array([(t[j]>=a-tol)and(t[j+1]<=b+tol) for j in range(len(t)-1)])
            ins=np.array([full[j:j+K+1].any() for j in range(n)])
            I=np.where(ins)[0]; E=np.zeros((n,len(I)))
            for j in range(n):
                if ins[j]: E[j,j-I[0]]=1;continue
                src=I[:K+1] if j<I[0] else I[-(K+1):]
                for p in src: E[j,p-I[0]]=np.prod([(j-q)/(p-q) for q in src if q!=p])
            s.E.append(E);s.kn.append(t)
        s.n=[E.shape[1] for E in s.E]
        r=np.concatenate([s.raw(0,np.array([c]))[0],-s.raw(1,np.array([c]))[0]])
        q,_=np.linalg.qr(np.column_stack([r,np.eye(len(r))[:,:]]));  # 拘束の核
        s.N=q[:,1:len(r)]
    def raw(s,k,x,d=0):
        t=s.kn[k]; n=len(t)-K-1
        return BSpline(t,np.eye(n),K,extrapolate=False)(x,nu=d)@s.E[k]
    def ev(s,k,x,d=0):
        o=0 if k==0 else s.n[0]
        return s.raw(k,x,d)@s.N[o:o+s.n[k]]
def quad(c,grids,h):
    out=[]
    for a,b in ((-1.,c),(c,1.)):
        p=[a,b]
        for sh in grids:
            j=np.arange(np.floor((a-sh)/h),np.ceil((b-sh)/h)+1); p+=list(sh+h*j)
        p=np.unique(np.clip(p,a,b)); p=p[np.r_[True,np.diff(p)>1e-14]]
        m=(p[1:]+p[:-1])/2; r=(p[1:]-p[:-1])/2
        out.append(((m[:,None]+r[:,None]*gx).ravel(),(r[:,None]*gw).ravel()))
    return out
def run(N,mu,rho,ceps,mode,T=0.5,cfl=0.5,exact=None,V=1.0,theta=0.37,verbose=False):
    h=2./N; nst=int(round(T/(cfl*h*h))); tau=T/nst; eps=ceps*tau*tau
    if exact is None:
        pi=np.pi; g=lambda t:1+.5*np.sin(3*t); gd=lambda t:1.5*np.cos(3*t); c0=lambda t:np.cos(2*t); cd=lambda t:-2*np.sin(2*t)
        sc=min(mu)
        q=lambda x,d:(2/pi)*(pi/2)**d*np.sin(pi*x/2+d*pi/2); r=lambda x,d:pi**d*np.cos(pi*x+d*pi/2)
        U=lambda k,x,t,d=0:c0(t)*r(x,d)+g(t)*q(x,d)*sc/mu[k]
        F=lambda k,x,t:rho[k]*(cd(t)*r(x,0)+gd(t)*q(x,0)*sc/mu[k])-mu[k]*U(k,x,t,2)
    else: U,F=exact
    def shift(t,m):
        if mode=='fix': return theta*h
        if mode=='toggle': return eps/2
        if mode=='sweep': return (theta*h-V*t)%h
    cache={}
    def pre(s0,sm,s1):
        key=(s0,sm,s1)
        if mode!='sweep' and key in cache: return cache[key]
        Z=[Space(h,s0,0.),Space(h,sm,eps),Space(h,s1,0.)]
        Q=quad(0.,(s0,sm,s1),h); Qv=quad(eps,(sm,),h)
        B=[[z.ev(k,Q[k][0]) for k in (0,1)] for z in Z]
        dBm=[Z[1].ev(k,Qv[k][0],1) for k in (0,1)]
        dB0=[Z[0].ev(k,Q[k][0],1) for k in (0,1)]; dBmq=[Z[1].ev(k,Q[k][0],1) for k in (0,1)]
        M=lambda i,j:sum(rho[k]*(B[i][k].T*Q[k][1])@B[j][k] for k in (0,1))
        A=sum(mu[k]*(dBm[k].T*Qv[k][1])@dBm[k] for k in (0,1))
        Mm=M(1,1)
        o=dict(Q=Q,Qv=Qv,B=B,dBm=dBm,dB0=dB0,dBmq=dBmq,A=A,M0=np.linalg.inv(M(0,0)),Mm=Mm,Mmi=np.linalg.inv(Mm),S=np.linalg.inv(2*Mm+tau*A),M1=np.linalg.inv(M(2,2)))
        cache.clear() if mode=='sweep' else None
        if mode!='sweep': cache[key]=o
        return o
    ip=lambda o,f,g_:sum(rho[k]*np.sum(o['Q'][k][1]*f[k]*g_[k]) for k in (0,1))
    l2=lambda o,f:np.sqrt(sum(np.sum(o['Q'][k][1]*f[k]**2) for k in (0,1)))
    y=None; Ev=0;Gn=Gm=Ge=D=Gsz=0;idr=0
    for n in range(nst):
        t0=n*tau;t1=t0+tau;tm=t0+tau/2
        o=pre(shift(t0,0),shift(tm,1),shift(t1,0));Q=o['Q'];X=[Q[0][0],Q[1][0]]
        w0=[U(k,X[k],t0) for k in (0,1)];w1=[U(k,X[k],t1) for k in (0,1)];wm=[(w0[k]+w1[k])/2 for k in (0,1)]
        pr=lambda i,Mi,f:Mi@sum(o['B'][i][k].T@(rho[k]*Q[k][1]*f[k]) for k in (0,1))
        P=lambda i,Mi,f:(lambda a:[o['B'][i][k]@a for k in (0,1)])(pr(i,Mi,f))
        if y is None: y=pr(0,o['M0'],w0)
        yn=[o['B'][0][k]@y for k in (0,1)]
        rhs=sum(o['B'][1][k].T@(Q[k][1]*(2*rho[k]*yn[k]+tau*F(k,X[k],tm))) for k in (0,1))
        am=o['S']@rhs; ym=[o['B'][1][k]@am for k in (0,1)]
        z=[2*ym[k]-yn[k] for k in (0,1)]
        y1=pr(2,o['M1'],z); yn1=[o['B'][2][k]@y1 for k in (0,1)]
        en=[yn[k]-w0[k] for k in (0,1)]; e1=[yn1[k]-w1[k] for k in (0,1)]
        Ev=max(Ev,l2(o,e1))
        D+=.5*ip(o,[z[k]-yn1[k] for k in (0,1)],[z[k]-yn1[k] for k in (0,1)])
        Gn+=tau*l2(o,[o['dB0'][k]@y-U(k,X[k],t0,1) for k in (0,1)])**2
        dwm=[(U(k,X[k],t0,1)+U(k,X[k],t1,1))/2 for k in (0,1)]
        Gm+=tau*l2(o,[o['dBmq'][k]@am-dwm[k] for k in (0,1)])**2
        pm=pr(1,o['Mmi'],wm); Ge+=tau*l2(o,[o['dBmq'][k]@(am-pm) for k in (0,1)])**2
        Gmf=[wm[k]-o['B'][1][k]@pm for k in (0,1)]; Gsz=max(Gsz,l2(o,Gmf))
        if verbose and n<5: # 187 3 節の恒等式
            P0w=P(0,o['M0'],w0);P1w=P(2,o['M1'],w1); a=[yn[k]-P0w[k] for k in (0,1)];b=[yn1[k]-P1w[k] for k in (0,1)]
            G0=[w0[k]-P0w[k] for k in (0,1)]; c=am-pm; cm=[o['B'][1][k]@c for k in (0,1)]
            x=[2*cm[k]-2*Gmf[k]-a[k]+G0[k] for k in (0,1)]; dl=[a[k]-P(1,o['Mmi'],a)[k] for k in (0,1)]
            ell=(rhs-2*sum(o['B'][1][k].T@(Q[k][1]*rho[k]*yn[k]) for k in (0,1)))/tau-o['A']@pm-(2/tau)*sum(o['B'][1][k].T@(Q[k][1]*rho[k]*(wm[k]-w0[k])) for k in (0,1))
            Px=P(2,o['M1'],x); gg=[2*Gmf[k]-G0[k] for k in (0,1)]; xr=[x[k]-Px[k] for k in (0,1)]
            R=ip(o,a,a)+ip(o,gg,gg)-2*tau*c@o['A']@c+2*tau*ell@c+4*ip(o,dl,Gmf)-ip(o,xr,xr)
            idr=max(idr,abs(ip(o,b,b)-R)/ip(o,b,b))
        y=y1
    return dict(Ev=Ev,Gn=Gn**.5,Gm=Gm**.5,Ge=Ge**.5,D=D,G=Gsz,id=idr)
