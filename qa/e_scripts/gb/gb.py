import numpy as np
gx,gw=np.polynomial.legendre.leggauss(8); gx=(gx+1)/2; gw=gw/2
def H(t):
    return np.array([1-10*t**3+15*t**4-6*t**5, t-6*t**3+8*t**4-3*t**5, .5*t**2-1.5*t**3+1.5*t**4-.5*t**5,
                     10*t**3-15*t**4+6*t**5, -4*t**3+7*t**4-3*t**5, .5*t**3-t**4+.5*t**5])
def kap_ccd(th):
    c,s=np.cos(th),np.sin(th); q=2*c**2+20*c+23
    return 9*s*(c+4)/q, 3*(1-c)*(19+11*c)/q
def kap_pade(th):
    c,s=np.cos(th),np.sin(th)
    return (14*s/9+np.sin(2*th)/18)/(1+2*c/3), (24*(1-c)/11+3*(1-np.cos(2*th))/22)/(1+4*c/11)
def kap_exp(th):
    c=np.cos(th)
    return 1.5*np.sin(th)-0.3*np.sin(2*th)+np.sin(3*th)/30, 3*(1-c)-0.3*(1-np.cos(2*th))+(1-np.cos(3*th))/45
SCH={"CCD":kap_ccd,"Pade6":kap_pade,"Exp6":kap_exp}
def psi_el0(x,th,k1,k2):
    """Bloch function on element [0,1]: Hermite from nodes 0 (data (1,i k1,-k2)) and 1 (e^{i th} * same)"""
    d0=np.array([1.0,1j*k1,-k2]); d1=np.exp(1j*th)*d0
    Hh=H(np.asarray(x)); return Hh[0]*d0[0]+Hh[1]*d0[1]+Hh[2]*d0[2]+Hh[3]*d1[0]+Hh[4]*d1[1]+Hh[5]*d1[2]
def g(th,dl,k1,k2):
    # <psi,psi> over one cell
    x=gx; n0=np.sum(gw*np.abs(psi_el0(x,th,k1,k2))**2)
    # <psi, T psi> = int_0^1 conj(psi(x)) psi(x-dl) dx ; x-dl in [-dl,1-dl]: for x<dl use element -1: psi(x-dl)=e^{-i th} psi_el0(x-dl+1)
    xa=gx*dl; wa=gw*dl          # x in [0,dl]
    xb=dl+gx*(1-dl); wb=gw*(1-dl)
    t1=np.sum(wa*np.conj(psi_el0(xa,th,k1,k2))*np.exp(-1j*th)*psi_el0(xa-dl+1,th,k1,k2))
    t2=np.sum(wb*np.conj(psi_el0(xb,th,k1,k2))*psi_el0(xb-dl,th,k1,k2))
    return (t1+t2)/n0
def G(th,dl,s1,s2):
    k1=SCH[s1](th)[0]; k2=SCH[s2](th)[1]; return g(th,dl,k1,k2)
def metrics(s1,s2,lam,dl=0.4,N=128):
    th=2*np.pi/lam; gg=G(th,dl,s1,s2); loss=1-abs(gg); ph=np.angle(gg)+th*dl
    e=1e-5; vg=-(np.angle(G(th+e,dl,s1,s2))-np.angle(G(th-e,dl,s1,s2)))/(2*e)/dl-1
    n=0.25*N/dl; return dict(g=gg,loss=loss,phase=ph,vg=vg,cum_loss=1-abs(gg)**n,cum_phase=n*ph,n=n)
if __name__=="__main__":
    print("K1 known answers:")
    mx=0
    for s in SCH:
        for lam in (2.5,3,4,6):
            th=2*np.pi/lam; k1,k2=SCH[s](th)
            e0=abs(g(th,0.0,k1,k2)-1) if True else 0; e1=abs(g(th,1.0,k1,k2)-np.exp(-1j*th)); a=abs(g(th,0.4,k1,k2))-1
            mx=max(mx,e0,e1); print("  %-6s lam=%.1f: |g(d=0)-1|=%.1e |g(d=1)-e^-ith|=%.1e |g(0.4)|-1=%.1e"%(s,lam,e0,e1,a))
    print("max known-answer error %.1e"%mx)
    print("\nmain table (delta=0.4)")
    for lam in (6,4,3,2.5):
        for s in SCH:
            m=metrics(s,s,lam); print("lam=%.1f %-6s: loss=%.3e phase=%+.3e vg_err=%+.3e | N=128: cum_loss=%.3e cum_phase=%+.3e (n=%.0f)"%(lam,s,m['loss'],m['phase'],m['vg'],m['cum_loss'],m['cum_phase'],m['n']))
    print("\nswaps at lambda=4 (k1 source, k2 source)")
    for s1,s2 in (("CCD","CCD"),("CCD","Pade6"),("Pade6","CCD"),("CCD","Exp6"),("Exp6","CCD"),("Pade6","Pade6"),("Exp6","Exp6")):
        m=metrics(s1,s2,4); print("(%-5s,%-5s): loss=%.3e phase=%+.3e vg_err=%+.3e"%(s1,s2,m['loss'],m['phase'],m['vg']))
