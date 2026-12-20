"""E: transport-only error propagation (B 7878839486): e^{n+1}=P U e^n - (I-P) u^{n+1};  rho-L2 inner product at the new interface positions.
 u_h^{n+1}=P_{n+1}U u_h^n (library transport step, tiefix), exact u^n = translated W2(xi). Measured per transport step."""
import sys, json
from ma import *
def ipl(a,b,w): return float((w*a) @ b)
def run(N,K,T=0.25):
    cf=Cfg(N,T=T,tiefix=True); n=2*K; tau=T/n; h=1.0/N
    c=cf.init("M0"); ints=list(cf.ints0)
    # step 0: e0 = u_h0 - u0 = -(I-P)u0
    def stepinfo(c0,ints0,tau):
        ints1=[(x+cf.U*tau)%1.0 for x in ints0]
        xq,wq=quad(cf.breaks(ints1,[(cf.nodes+cf.U*tau)%1.0]))
        P1,_=cf.eval(xq,ints1); P0,_=cf.eval((xq-cf.U*tau)%1.0,ints0); rho1=cf.rho(xq,ints1); w=rho1*wq
        return ints1,xq,wq,w,P1,P0
    rec=dict(e2=[],gen=[],damp=[],orth=[],bal=[],R2=[],near=[],nearR=[]); 
    # exact function and its projection at time 0
    def proj_exact(ints_,xq,w,P1,t):
        uex=cf.vex(xq,t,"M0"); sw=np.sqrt(w); Q,R=np.linalg.qr(sw[:,None]*P1)
        cc=np.linalg.solve(R,Q.T @ (sw*uex)); return uex,cc
    xq0,wq0=quad(cf.breaks(ints)); P0_,_=cf.eval(xq0,ints); w0=cf.rho(xq0,ints)*wq0
    uex0,cc0=proj_exact(ints,xq0,w0,P0_,0.0); e0=P0_ @ c-uex0
    e2_prev=ipl(e0,e0,w0); rec['e2'].append(e2_prev); e2_0=e2_prev
    eU_prev=e0  # pointwise values of e^n on previous quadrature; recompute translated values each step via evaluate function
    cprev,intsprev=c,ints; tprev=0.0; cexprev=cc0
    for s in range(n):
        t1=(s+1)*tau
        ints1,xq,wq,w,P1,P0=stepinfo(c,ints,tau)
        uh0_tr=P0 @ c                                     # U u_h^n at new points
        sw=np.sqrt(w); Q1,R1=np.linalg.qr(sw[:,None]*P1)
        z=cf.zconst(); ubar=(sw**2 @ uh0_tr)/(sw**2).sum()
        cn=np.linalg.solve(R1,Q1.T @ (sw*(uh0_tr-ubar)))+ubar*z      # same as cf.transport (const split)
        uh1=P1 @ cn; f=uh0_tr-uh1                          # (I-P)U u_h
        uex1,ccx=proj_exact(ints1,xq,w,P1,t1); Ru=P1 @ ccx-uex1   # P u - u  => R=(I-P)u = -Ru
        R=-Ru
        # exact translated old error U e^n = U u_h^n - u^{n+1}  (u^{n+1}=U u^n exactly)
        Ue=uh0_tr-uex1
        e1=uh1-uex1
        e2_new=ipl(e1,e1,w); Ue2=ipl(Ue,Ue,w); e2_old=rec['e2'][-1]
        # B identity terms
        gen=ipl(R,R,w); FR=f-R; damp=ipl(FR,FR,w)
        PUe=uh1-(P1 @ ccx)                                  # P U e^n = u_h^{n+1} - P u^{n+1}
        orth=ipl(PUe,R,w)/max(np.sqrt(ipl(PUe,PUe,w)*gen),1e-300)
        rec['e2'].append(e2_new); rec['gen'].append(gen); rec['damp'].append(damp); rec['orth'].append(float(orth))
        rec['bal'].append((e2_new-e2_old-(gen-damp))/max(e2_new,gen,damp,1e-300)); rec['R2'].append(gen)
        # concentration near interfaces (3 cells)
        near=np.zeros(len(xq),bool)
        for ii in ints1: near|=(np.abs(((xq-ii+0.5)%1.0)-0.5)<3*h)
        rec['near'].append(float(ipl(e1*near,e1,w)/max(e2_new,1e-300))); rec['nearR'].append(float(ipl(R*near,R,w)/max(gen,1e-300)))
        c,ints=cn,ints1
    un=cf.nodal(c,ints); En=float(np.abs(un-cf.vex(cf.nodes,T,"M0")).max())
    return dict(N=N,K=K,e2_final=rec['e2'][-1],e2_0=e2_0,Egen=float(sum(rec['gen'])),Edamp=float(sum(rec['damp'])),maxR=float(np.sqrt(max(rec['R2']))),
                orth=float(np.abs(rec['orth']).max()),bal=float(np.abs(rec['bal']).max()),nodal=En,near_final=rec['near'][-1],nearR_mean=float(np.mean(rec['nearR'])),n=2*K)
if __name__=="__main__":
    out=[]
    for N,K in [(int(a),int(b)) for a,b in (x.split(",") for x in sys.argv[1:])]:
        r=run(N,K); out.append(r)
        print("N=%d K=%d n=%d  ||e||_rho=%.3e nodal=%.3e | e0^2=%.3e Sum gen=%.3e Sum damp=%.3e (e2_final=%.3e)| max||R||=%.3e | orth %.1e bal %.1e | near(e)=%.2f near(R)=%.2f"%(N,K,r['n'],np.sqrt(r['e2_final']),r['nodal'],r['e2_0'],r['Egen'],r['Edamp'],r['e2_final'],r['maxR'],r['orth'],r['bal'],r['near_final'],r['nearR_mean']),flush=True)
    json.dump(out,open("transonly_%s.json"%("_".join(sys.argv[1:]).replace(",","x")),"w"),indent=1)
