"""E: M-A minimal independent implementation (spec 7834143793). 1-D periodic, U const.
 rho_t+U rho_x=0, mu_t+U mu_x=0, rho(v_t+U v_x)=(mu v_x)_x+F.  Strang: T(dt/2) V_CN(dt; interfaces at mid) T(dt/2).
 T = exact characteristic transport + rho-weighted L2 projection onto V_h^Gamma (QR, constant-direction split, carried points not needed: general union of breaks)
 V = CCD-jet quintic Hermite + localized chi_k (direct, cancellation-free) [kind 'chi': m=3 at both interfaces] or membrane A-space [kind 'mem']
 NOT a plain 2-unknown CCD solve (CCD-derived space)."""
import sys, os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','gal')); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','s3')); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','cmp5'))
import numpy as np
from gal import VG
from galfix import VGfix
from s3 import quad
class Cfg:
    def __init__(s,N,rhoB=1000.0,muB=1000.0,delta=0.5,alpha0=0.25,U=1.0,T=0.25,kind=None,rhoA=1.0,muA=1.0,comp=(1.0,1.0),steady=False,tiefix=False):
        s.steady=steady;s.comp=comp;s.N=N;s.h=1.0/N;s.rhoB=rhoB;s.muB=muB;s.delta=delta;s.alpha0=alpha0;s.U=U;s.T=T;s.rhoA=rhoA;s.muA=muA
        s.kind=kind or ("chi" if delta>=0.25 else "mem"); s.V=(VGfix if tiefix else VG)(N,3,[0.0,0.5])
        s.nodes=np.arange(N)*s.h
        s.ints0=[(alpha0*s.h)%1.0,(alpha0*s.h+delta)%1.0]
    def ints_at(s,t): return [(x+s.U*t)%1.0 for x in s.ints0]
    def nd(s): return s.N+6
    # --- coefficient fields
    def rho(s,x,ints): return np.where(((np.asarray(x)-ints[0])%1.0)<((ints[1]-ints[0])%1.0),s.rhoB,s.rhoA)
    def mu(s,x,ints): return np.where(((np.asarray(x)-ints[0])%1.0)<((ints[1]-ints[0])%1.0),s.muB,s.muA)
    def eval(s,x,ints):
        s.V.ints=list(ints); P,dP=s.V.eval(x)
        if s.kind=="chi": return P,dP
        N=s.N; x=np.asarray(x)%1.0; s1,s2=ints; w=(s2-s1)%1.0; u=(x-s1)%1.0; inm=u<w
        B2=np.where(inm,u*(w-u)/2,0.0)/w**2; dB2=np.where(inm,(w-2*u)/2,0.0)/w**2
        B3=np.where(inm,u*(w-u)*(2*u-w)/3,0.0)/w**3; dB3=np.where(inm,(-(2*u-w)**2+2*u*(w-u))/3,0.0)/w**3
        sel=np.hstack([P[:,:N+3],P[:,N+3:N+4],B2[:,None],B3[:,None]]); dsel=np.hstack([dP[:,:N+3],dP[:,N+3:N+4],dB2[:,None],dB3[:,None]])
        return sel,dsel
    def zconst(s):
        z=np.zeros(s.nd()); z[:s.N]=1.0; return z
    # --- manufactured solution in xi (interface 1 at xi=0): heavy phase xi in [0,delta)
    def _cs(s):
        d=s.delta; I2=lambda x: np.sin(4*np.pi*x)/(4*np.pi); I3=lambda x:(-np.cos(4*np.pi*x)+np.sin(4*np.pi*x))/(4*np.pi)
        out=[]
        for I in (I2,I3):
            num=(I(d)-I(0.0))/s.muB+(I(1.0)-I(d))/s.muA; den=d/s.muB+(1-d)/s.muA; out.append(-num/den)
        return out
    def W(s,j,xi):
        xi=np.asarray(xi,float)%1.0; d=s.delta; c=s._cs()[j-2]
        I=(lambda x: np.sin(4*np.pi*x)/(4*np.pi)) if j==2 else (lambda x:(-np.cos(4*np.pi*x)+np.sin(4*np.pi*x))/(4*np.pi))
        inB=xi<d
        wB=(I(xi)-I(0.0)+c*xi)/s.muB
        wA=(I(d)-I(0.0)+c*d)/s.muB+(I(xi)-I(d)+c*(xi-d))/s.muA
        return np.where(inB,wB,wA)
    def tau(s,j,xi):
        xi=np.asarray(xi,float)%1.0; c=s._cs()[j-2]
        return (np.cos(4*np.pi*xi) if j==2 else np.sin(4*np.pi*xi)+np.cos(4*np.pi*xi))+c
    def ab(s,t):
        if s.steady: return s.comp[0],s.comp[1],0.0,0.0
        return s.comp[0]*np.cos(2*np.pi*t),s.comp[1]*np.sin(2*np.pi*t),-s.comp[0]*2*np.pi*np.sin(2*np.pi*t),s.comp[1]*2*np.pi*np.cos(2*np.pi*t)
    def vex(s,x,t,mode="M2"):
        xi=(np.asarray(x)-s.ints_at(t)[0])%1.0
        if mode=="M0": return s.W(2,xi)
        a,b,_,_=s.ab(t); return a*s.W(2,xi)+b*s.W(3,xi)
    def tauex(s,x,t,mode="M2"):
        xi=(np.asarray(x)-s.ints_at(t)[0])%1.0
        if mode=="M0": return s.tau(2,xi)
        a,b,_,_=s.ab(t); return a*s.tau(2,xi)+b*s.tau(3,xi)
    def Fsrc(s,x,t,ints):
        xi=(np.asarray(x)-ints[0])%1.0; a,b,da,db=s.ab(t); rho=s.rho(x,ints)
        return rho*(da*s.W(2,xi)+db*s.W(3,xi))+4*np.pi*a*np.sin(4*np.pi*xi)-4*np.pi*b*(np.cos(4*np.pi*xi)-np.sin(4*np.pi*xi))
    # --- steps
    def breaks(s,ints,extra=()): return np.concatenate([s.nodes,np.array(ints)]+[np.array(e) for e in extra])
    def transport(s,c,ints,tau):
        ints1=[(x+s.U*tau)%1.0 for x in ints]
        xq,wq=quad(s.breaks(ints1,[(s.nodes+s.U*tau)%1.0]))
        P1,_=s.eval(xq,ints1); P0,_=s.eval((xq-s.U*tau)%1.0,ints)
        sw=np.sqrt(s.rho(xq,ints1)*wq)
        z=s.zconst(); u0=P0 @ c; ubar=(sw**2 @ u0)/(sw**2).sum(); cp=c-ubar*z
        Q1,R1=np.linalg.qr(sw[:,None]*P1)
        cn=np.linalg.solve(R1,Q1.T @ (sw*(P0 @ cp)))+ubar*z
        before=(sw**2) @ (u0**2); after=(sw**2) @ ((P1 @ cn)**2)
        return cn,ints1,0.5*(before-after),before
    def visc(s,c,ints,dt,tmid,src=True):
        xq,wq=quad(s.breaks(ints)); P,dP=s.eval(xq,ints); rho=s.rho(xq,ints); mu=s.mu(xq,ints)
        M=(P*(rho*wq)[:,None]).T @ P; K=(dP*(mu*wq)[:,None]).T @ dP
        f=(P*(wq*s.Fsrc(xq,tmid,ints))[:,None]).sum(0) if src else np.zeros(P.shape[1])
        D=1.0/np.sqrt(np.diag(M)); Ms=M*np.outer(D,D); Ks=K*np.outer(D,D)
        rhs=(Ms-0.5*dt*Ks) @ (c/D)+dt*(f*D)
        cn=np.linalg.solve(Ms+0.5*dt*Ks,rhs)*D
        cb=0.5*(c+cn); E0=0.5*c @ M @ c; E1=0.5*cn @ M @ cn
        resid=(E1-E0)-(-dt*cb @ K @ cb+dt*cb @ f)
        return cn,E0,E1,resid,dt*cb @ K @ cb
    def init(s,mode="M2"):
        ints=s.ints0; xq,wq=quad(s.breaks(ints)); P,_=s.eval(xq,ints); sw=np.sqrt(s.rho(xq,ints)*wq)
        if mode=="M3": v=s.W(2,(xq-ints[0])%1.0)+s.W(3,(xq-ints[0])%1.0)
        elif mode=="F2": v=s.W(2,(xq-ints[0])%1.0)
        elif mode=="F3": v=s.W(3,(xq-ints[0])%1.0)
        else: v=s.vex(xq,0.0,mode)
        return np.linalg.lstsq(sw[:,None]*P,sw*v,rcond=None)[0]
    def nodal(s,c,ints): P,_=s.eval(s.nodes+1e-12*s.h,ints); return P @ c
    def run(s,K,mode="M2",hist=0,visc_on=True,src=True):
        """mode: M2 manufactured; M0 transport only; M3 free decay (no source)."""
        T=s.T; dt=T/K; c=s.init(mode); ints=list(s.ints0); diag=dict(numdiss=0.0,gT=1.0,cnres=0.0,visc=0.0,Ecn=[],hist=[])
        for n in range(K):
            t0=n*dt
            c,ints,nd1,_=s.transport(c,ints,dt/2); diag['numdiss']+=nd1
            if visc_on:
                use_src=(src and mode=="M2")
                c,E0,E1,res,vd=s.visc(c,ints,dt,t0+dt/2,use_src); diag['cnres']=max(diag['cnres'],abs(res)/max(abs(E0),1e-300)); diag['visc']+=vd
            c,ints,nd2,_=s.transport(c,ints,dt/2); diag['numdiss']+=nd2
            if hist and ((n+1)%max(1,K//hist)==0):
                un=s.nodal(c,ints); ue=s.vex(s.nodes,(n+1)*dt,mode) if mode!="M3" else None
                diag['hist'].append(((n+1)*dt,None if ue is None else float(np.abs(un-ue).max())))
        un=s.nodal(c,ints); return un,c,ints,diag
    def errors(s,un,c,ints,mode="M2"):
        ue=s.vex(s.nodes,s.T,mode); E=float(np.abs(un-ue).max())
        xq,wq=quad(s.breaks(ints)); P,dP=s.eval(xq,ints); rho=s.rho(xq,ints); e=P @ c-s.vex(xq,s.T,mode)
        L2=float(np.sqrt((rho*wq) @ e**2/((rho*wq) @ s.vex(xq,s.T,mode)**2)))
        mom=float(abs((rho*wq) @ e)); 
        xf=(np.arange(s.N)+0.5)*s.h; Pf,dPf=s.eval(xf,ints); tau=s.mu(xf,ints)*(dPf @ c); te=s.tauex(xf,s.T,mode)
        ds=np.abs(tau-te); near=np.zeros(s.N,bool)
        for ii in ints:
            k0=int(np.floor(ii*s.N+1e-9))
            for k in range(-3,4): near[(k0+k)%s.N]=True
        return dict(E=E,L2=L2,mom=mom,S_near=float(ds[near].max()),S_far=float(ds[~near].max()))
