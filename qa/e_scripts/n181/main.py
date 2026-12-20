from impl import *
import time, json, sys
CONF=[(Fr(1,2),Fr(1,2)),(Fr(1,8),Fr(1,8)),(Fr(1,2),Fr(1,8)),(Fr(1,8),Fr(1,2))]
rng=np.random.default_rng(20261218)
out={}
def rel(a,b): return float(np.abs(a-b).max()/max(np.abs(b).max(),1e-300))
def fl(X): return np.array(X.astype(float))
opsE=ring(True); opsF=ring(False)

def pieces(ops,b,u,ex):
    Q,P,Z,L,F,A,B=ops['Q'],ops['P'],ops['Z'],ops['L'],ops['F'],ops['A'],ops['B']
    H,R=b['H'],b['R']
    z=solve(Q,u)
    Rz=R @ z
    dv=solve(H,solve(Q,Rz))
    vG=P @ z+dv; wG=Z @ z+L @ dv
    J=Q @ H-H @ Q
    HiJ=solve(H,J)
    Fm=F                      # 2N x N : rows 0..N-1 for v-row, N..2N-1 for w-row
    Hi_RJP=solve(H,Rz+J @ (P @ z))
    sysm=A+Fm @ HiJ @ np.hstack([np.eye(N) if not ex else eye(N,True),zeros((N,N),ex)])
    rhs=B @ u+Fm @ Hi_RJP
    vw=solve(sysm,rhs)
    return dict(z=z,vG=vG,wG=wG,v=vw[:N],w=vw[N:],dv=dv,sys=sysm)

# ---------- M1 exact rational
t0=time.time()
for k,(t1,t2) in enumerate(CONF):
    b=build(opsE,t1,t2,True)
    u=np.array([Fr(int(x),7) for x in rng.integers(-20,21,N)],dtype=object)
    p=pieces(opsE,b,u,True)
    dv_=absmax(p['v']-p['vG']); dw_=absmax(p['w']-p['wG'])
    # constant
    p1=pieces(opsE,b,np.array([Fr(1)]*N,dtype=object),True)
    out["M1_%s_%s"%(t1,t2)]=dict(v=dv_,w=dw_,const_v=absmax(p1['v']),const_w=absmax(p1['w']),dvnz=sum(1 for x in p['dv'] if x!=0),
        energy_resid=absmax((b['K0']+b['R'])+(b['K0']+b['R']).T-b['Md']),Rsym_resid=absmax(b['R']+b['R'].T-b['E']))
    print("M1",t1,t2,out["M1_%s_%s"%(t1,t2)],"%.1fs"%(time.time()-t0),flush=True)
# ---------- M2 float
for k,(t1,t2) in enumerate(CONF):
    b=build(opsF,float(t1),float(t2),False)
    for name,u in (("rand",rng.standard_normal(N)),("smooth",np.sin(2*np.pi*np.arange(N)/N)+0.3*np.cos(4*np.pi*np.arange(N)/N)),("const",np.ones(N))):
        p=pieces(opsF,b,u,False)
        sc_v=max(np.abs(p['vG']).max(),1.0 if name=="const" else 0); sc_w=max(np.abs(p['wG']).max(),1.0 if name=="const" else 0)
        cs=np.linalg.cond(p['sys'])
        r=dict(v=float(np.abs(p['v']-p['vG']).max()/ (sc_v if name!="const" else 1)),w=float(np.abs(p['w']-p['wG']).max()/(sc_w if name!="const" else 1)),cond=float(cs),
               dv_near=float(np.abs(p['dv'][[7,8,9,23,24,25]]).max()),dv_far=float(np.abs(p['dv'][[15,16,17,31,0,1]]).max()),vG=float(np.abs(p['vG']).max()))
        # z solves: dense / FFT / CG
        z1=p['z']; q=opsF['Q'][0]
        zq=np.fft.ifft(np.fft.fft(u)/np.fft.fft(q)).real
        zc=np.zeros(N); r_=u-opsF['Q'] @ zc; pp=r_.copy()
        for it in range(200):
            Ap=opsF['Q'] @ pp; a=(r_ @ r_)/(pp @ Ap); zc+=a*pp; rn=r_-a*Ap
            if np.linalg.norm(rn)<1e-15*np.linalg.norm(u): break
            pp=rn+(rn @ rn)/(r_ @ r_)*pp; r_=rn
        r["z_fft"]=float(np.abs(z1-zq).max()/max(np.abs(z1).max(),1e-300)); r["z_cg"]=float(np.abs(z1-zc).max()/max(np.abs(z1).max(),1e-300)); r["cg_it"]=it
        out["M2_%s_%s_%s"%(t1,t2,name)]=r
        print("M2",t1,t2,name,r,flush=True)
# ---------- M3 energy identity (float)
for (t1,t2) in CONF:
    f1,f2=float(t1),float(t2)
    b=build(opsF,f1,f2,False)
    K=b['K0']+b['R']; res=np.abs(K+K.T-b['Md']).max()/np.abs(b['Md']).max()
    z=rng.standard_normal(N); rate=z @ (b['Md']-K-K.T) @ z/2; scl=abs(z @ b['Md'] @ z)+2*abs(z @ K @ z)
    ctrl=z @ (b['Md']-b['K0']-b['K0'].T) @ z/2
    # finite difference of M
    dl=1e-3
    Mp=build(opsF,f1-dl,f2+dl,False,withR=False)['M']; Mm=build(opsF,f1+dl,f2-dl,False,withR=False)['M']   # tau=+dl: t1-dl,t2+dl
    fd=(Mp-Mm)/(2*dl); fdres=np.abs(fd-b['Md']).max()/np.abs(b['Md']).max()
    out["M3_%s_%s"%(t1,t2)]=dict(matres=float(res),rate_rel=float(abs(rate)/scl),ctrl_rate_rel=float(abs(ctrl)/scl),fd=float(fdres))
    print("M3",t1,t2,out["M3_%s_%s"%(t1,t2)],flush=True)
# ---------- M4 trajectory
def traj(t1,t2,withR,tau_end,dt=2.5e-4):
    f1,f2=float(t1),float(t2)
    def mats(tau):
        b=build(opsF,f1-tau,f2+tau,False,withR=withR); return b['M'],b['K0']+b['R']
    z=np.random.default_rng(7).standard_normal(N); 
    M0,_=mats(0.0); E0=0.5*z @ M0 @ z; ns=int(round(tau_end/dt)); worst=0.0
    f=lambda zz,Mk: -np.linalg.solve(Mk[0],Mk[1] @ zz)
    Ma=mats(0.0)
    for s in range(ns):
        tau=s*dt; Mh=mats(tau+dt/2); Mb=mats(tau+dt)
        k1=f(z,Ma); k2=f(z+dt/2*k1,Mh); k3=f(z+dt/2*k2,Mh); k4=f(z+dt*k3,Mb)
        z=z+dt/6*(k1+2*k2+2*k3+k4); Ma=Mb
        if s%200==0 or s==ns-1: worst=max(worst,abs(0.5*z @ Ma[0] @ z-E0)/E0)
    return float((0.5*z @ Ma[0] @ z-E0)/E0),worst,ns
tm=time.time()
for (t1,t2) in CONF:
    te=min(0.3,float(t1)-0.025)
    d1=traj(t1,t2,True,te); d0=traj(t1,t2,False,te)
    out["M4_%s_%s"%(t1,t2)]=dict(tau_end=te,steps=d1[2],drift_corrected=d1[0],worst_corrected=d1[1],drift_control_noR=d0[0],worst_control=d0[1],sec=time.time()-tm)
    print("M4",t1,t2,out["M4_%s_%s"%(t1,t2)],flush=True)
json.dump(out,open("main_out.json","w"),indent=1,default=str)
print("DONE")
