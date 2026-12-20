from gal import *
import json
EPS=2.2e-16
Ns=(32,64,128,256); al=0.25
def tau_exact(test,xif):
    xi=xif-al*(1.0/len(xif))   # placeholder replaced below
def run_gal(N,m,test):
    h=1.0/N; ints=(al*h,al*h+0.5); V=VG(N,m,ints)
    xq,wq=quad(V.breaks()); P,dP=V.eval(xq)
    xi_q=(xq-al*h)%1.0; mu=mu_of(xi_q)
    K=(dP*(mu*wq)[:,None]).T @ dP
    cs=cmp5.Case(N,al)
    u_ex,_,_=cmp5.exact(cs,test)
    if test==1: rhs=-LAMBDA*((dP*(mu*wq)[:,None]).sum(0))
    else:
        f=cmp5.exact(cs,test)[1]            # nodal only; need f at xq
        xi=xi_q
        fq=4*np.pi*np.sin(4*np.pi*xi) if test==2 else -4*np.pi*np.cos(4*np.pi*xi)+4*np.pi*np.sin(4*np.pi*xi)
        rhs=(P*(wq*fq)[:,None]).sum(0)
    xn=np.arange(N)*h; Pn,dPn=V.eval(xn+1e-12*h) 
    rowc=Pn.mean(0); nd=V.nd
    A=np.zeros((nd+1,nd+1)); A[:nd,:nd]=K; A[:nd,nd]=rowc; A[nd,:nd]=rowc
    sol=np.linalg.solve(A,np.concatenate([rhs,[0.0]])); c=sol[:nd]
    uh=Pn @ c; e=(uh-uh.mean())-(u_ex-u_ex.mean()); E=float(np.abs(e).max())
    # scaled cond of K on complement of constants
    dg=np.sqrt(np.diag(K)); Ks=K/np.outer(dg,dg); ev=np.sort(np.linalg.eigvalsh((Ks+Ks.T)/2)); pos=ev[ev>1e-9*ev.max()]; cond=float(ev.max()/pos.min())
    floor=10*EPS*cond*float(np.abs(u_ex-u_ex.mean()).max())
    # stress at face centres
    xf=(np.arange(N)+0.5)*h; Pf,dPf=V.eval(xf); xif=(xf-al*h)%1.0
    tau_h=mu_of(xif)*(dPf @ c)+ (mu_of(xif)*LAMBDA if test==1 else 0.0)
    return dict(E=E,floor=floor,cond=cond,tau_h=tau_h,xif=xif,rhs_sum=float(abs(rhs.sum())),
                Efine=None), 
def tau_ex(test,xif):
    if test==1: return np.ones_like(xif)
    if test==2: return np.cos(4*np.pi*xif)
    return np.sin(4*np.pi*xif)+np.cos(4*np.pi*xif)
def stress_metrics(N,tau_h,xif,test):
    d=np.abs(tau_h-tau_ex(test,xif))
    near=np.zeros(N,bool)
    for c in (0,N//2):
        for k in range(-3,4): near[(c+k)%N]=True
    return float(d[near].max()),float(d[~near].max())
def run_std(N,name,test):
    cs=cmp5.Case(N,al); K,rf=cmp5.operators(cs)[name]; r=cmp5.evaluate(cs,name,K,rf,test)
    rhs=rf(test); uh,lam=cmp5.solve_bordered(K,rhs)
    u_ex=cmp5.exact(cs,test)[0]
    ev=np.sort(np.linalg.eigvalsh((K+K.T)/2)); pos=ev[ev>1e-9*ev.max()]; cond=float(ev.max()/pos.min())
    floor=10*EPS*cond*float(np.abs(u_ex-u_ex.mean()).max())
    h=cs.h; B=cs.B(); K0=cs.K0()
    ub=uh+(cs.x*LAMBDA if test==1 else 0.0)   # total u (nodal) ; for test1 u_tot = utilde + Lambda x ; wraparound face: add Lambda*h only per face via B(Lambda x)=Lambda h
    Bu=B @ uh+(LAMBDA*h if test==1 else 0.0)
    if name in ('K0','K0+J1'): F=cs.mf*Bu
    else:
        ops=cmp5.ring_ops(N); WG=cmp5.WGamma(cs,ops)
        a=LAMBDA*h*(B.T @ cs.mf)
        K0u=K0 @ uh+(a if test==1 else 0.0)
        F=cs.mf*Bu+cs.mf*(B @ (WG @ K0u))
    tau=F/h
    # face k centre xi_f = xi_k + h/2
    return dict(E=r['err'],floor=floor,cond=cond,tau=tau,xif=(cs.xi+h/2)%1.0)
out={}
rows=[('Gal_m3',3),('Gal_m2',2),('KG_full',None),('K0',None)]
for name,m in rows:
    for test in (1,2,3):
        recs=[]
        for N in Ns:
            if m is not None:
                r=run_gal(N,m,test)[0]; sn,sf=stress_metrics(N,r['tau_h'],r['xif'],test)
            else:
                r=run_std(N,name,test); sn,sf=stress_metrics(N,r['tau'],r['xif'],test)
            recs.append(dict(N=N,E=r['E'],floor=r['floor'],cond=r['cond'],S_near=sn,S_far=sf))
        E=[x['E'] for x in recs]; sl=[float(np.log2(E[i]/E[i+1])) if E[i+1]>0 else float('nan') for i in range(3)]
        Sn=[x['S_near'] for x in recs]; sls=[float(np.log2(Sn[i]/Sn[i+1])) if Sn[i+1]>0 else float('nan') for i in range(3)]
        out["%s_t%d"%(name,test)]=dict(rows=recs,E_slopes=sl,S_near_slopes=sls)
        print("%-8s t%d E="%(name,test),["%.2e"%x for x in E],"slopes",["%.2f"%s for s in sl],"floor256 %.1e cond %.1e"%(recs[-1]['floor'],recs[-1]['cond']),"| S_near",["%.2e"%x for x in Sn],"slopes",["%.2f"%s for s in sls],"S_far256 %.2e"%recs[-1]['S_far'],flush=True)
json.dump(out,open("main_out.json","w"),indent=1)
print("DONE")
