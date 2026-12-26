import numpy as np,sys
exec(open('s258b.py').read().split("print(\"N  |")[0])
def knots_q(h,x0s,W1=1.0):
    kn=set([0.0,W1])
    for x0 in x0s:
        k0=int(np.floor(-x0/h))-6; k1=int(np.ceil((W1-x0)/h))+6
        kn|=set(x0+k*h for k in range(k0,k1) if 0<x0+k*h<W1)
    kn=sorted(kn); xs=[];ws=[]
    for a,b in zip(kn[:-1],kn[1:]): xs.append(0.5*(b+a)+0.5*(b-a)*GX); ws.append(0.5*(b-a)*GW)
    return np.concatenate(xs),np.concatenate(ws)
def idxs(h,x0,W1=1.0):
    k0=int(np.floor(-x0/h))-6; k1=int(np.ceil((W1-x0)/h))+6
    return [k for k in range(k0,k1+1) if (k*h+x0<W1) and ((k+4)*h+x0>0)]
class Fn:
    def __init__(s,h,x0,idx,c): s.h,s.x0,s.idx,s.c=h,x0,idx,c
    def __call__(s,x): return s.c @ np.array([bs(0,(x-s.x0)/s.h-k) for k in s.idx])
def basis(h,x0,idx,x):
    Bm=np.array([bs(0,(x-x0)/h-k) for k in idx]); dBm=np.array([dbs(0,(x-x0)/h-k)/h for k in idx]); return Bm,dBm
def mats(h,x0,x,w):
    idx=idxs(h,x0); Bm,dBm=basis(h,x0,idx,x); nr=np.sqrt(np.sum(Bm*Bm*w,1)); Bm=Bm/nr[:,None]; dBm=dBm/nr[:,None]
    return idx,nr,Bm,dBm,(Bm*w) @ Bm.T,(dBm*w) @ dBm.T
def solve_sym(G,rhs): return np.linalg.solve(G,rhs)
def fn_from(h,x0,idx,nr,q): return Fn(h,x0,idx,q/nr)
def run(N,X,alpha,m,scheme,V=1.0,nu_fix=None,tau_fix=None,theta=None):
    h=1.0/N; tau=alpha*h/V if tau_fix is None else tau_fix; nu=X*h*h/tau if nu_fix is None else nu_fix
    off=0.37*h; ex=lambda x,t: np.cos(np.pi*x)*np.exp(-nu*np.pi**2*t)
    x0_=off; x,w=knots_q(h,[x0_]); idx,nr,Bm,dBm,G,S=mats(h,x0_,x,w)
    q=solve_sym(G,(Bm*w) @ ex(x,0.0)); y=fn_from(h,x0_,idx,nr,q); ys=[y]; errs=[]; 
    def l2err(yf,xc,t,wc): e=yf(xc)-ex(xc,t); return np.sqrt(np.sum(wc*e*e)),np.sqrt(np.sum(wc*ex(xc,t)**2)),e
    ev=[]
    for n in range(m):
        t0=n*tau; xa=off+V*t0; xm=off+V*(t0+tau/2); xb=off+V*(t0+tau)
        x,w=knots_q(h,[xa,xm,xb])
        y0=ys[-1](x)
        idm,nrm,Bmm,dBmm,Gm,Sm=mats(h,xm,x,w); id1,nr1,B1,dB1,G1,S1=mats(h,xb,x,w)
        use_bdf=(scheme=='B' and n>=1)
        if scheme=='M' or (scheme=='B' and n==0):
            qm=solve_sym(Gm+0.5*tau*nu*Sm,(Bmm*w) @ y0); ymv=qm @ Bmm
            q1=solve_sym(G1,(B1*w) @ (2*ymv-y0))
        elif scheme=='T':
            th=theta; qm=solve_sym(Gm+th*tau*nu*Sm,(Bmm*w) @ y0); ymv=qm @ Bmm
            q1=solve_sym(G1,(B1*w) @ (y0+(ymv-y0)/th))
        else:
            ym1=ys[-2](x); q1=solve_sym(3*G1+2*tau*nu*S1,(B1*w) @ (4*y0-ym1))
        ys.append(fn_from(h,xb,id1,nr1,q1))
        xc,wc=knots_q(h,[xb]); en,nrm_,e=l2err(ys[-1],xc,(n+1)*tau,wc); ev.append((en/nrm_,e,xc,wc))
    # 符号の入れ替わり：同じ点での e^{n+1}, e^n（求積が変わるので共通の細かい点で評価）
    xf=np.linspace(0,1,2001); wf=np.full(2001,1/2000.0); es=[ys[i](xf)-ex(xf,i*tau) for i in range(len(ys))]
    Sr=[np.linalg.norm(es[i+1]+es[i])/max(np.linalg.norm(es[i+1]-es[i]),1e-300) for i in range(2,len(es)-1)]
    return ev[-1][0],max(v[0] for v in ev),np.mean(Sr)
if __name__=='__main__':
    print("道具の行（V=0：格子を止める）：ν=0.05・N=32・T=0.2 固定：τ=0.02,0.01,0.005 の誤差と傾き")
    for sch in ('M','B'):
        r=[];
        for tau in (0.02,0.01,0.005):
            m=int(round(0.2/tau)); r.append(run(32,0,0.5,m,sch,V=0.0,nu_fix=0.05,tau_fix=tau)[0])
        print("  (%s) 誤差 %s 傾き %s"%(sch,"/".join("%.2e"%v for v in r),"/".join("%.2f"%(np.log(a/b)/np.log(2)) for a,b in zip(r[:-1],r[1:]))),flush=True)
    for N in (32,64):
        for X in (0.1,1,10,100):
            out=[]
            for sch,th in (('M',None),('B',None),('T',0.6),('T',1.0)):
                out.append(run(N,X,0.5,16,sch,theta=th))
            print("N=%d X=ντ/h²=%g： "%(N,X)+"  ".join("%s%s 誤差(最終/最大)=%.2e/%.2e S=%.2f"%(s,'' if t is None else t,o[0],o[1],o[2]) for (s,t),o in zip((('M',None),('B',None),('T',0.6),('T',1.0)),out)),flush=True)
