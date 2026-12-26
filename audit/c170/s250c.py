# C：D と同じ L² の射影（c=M⁻¹∫φ̃_j p dσ，p=厳密な円の媒介変数表示）で曲線を作った κ̃ の行。CCD の結果ではない。
import sys,os; sys.argv=['x']
import runpy,numpy as np
g=runpy.run_path('s250_rho_nodes.py',run_name='lib')
build=g['build'];per=g['per'];GX=g['GX'];GW=g['GW']
def thfun(NG,mode,eps):
    a=np.sqrt(2)-1
    if mode=='eps': return lambda s: 2*np.pi*(s+eps*NG/(2*np.pi)*np.sin(2*np.pi*s/NG))/NG
    S=lambda t: t*(1+a/2)-a*np.sin(4*t)/8; L=S(2*np.pi)
    def f(s):
        s=np.asarray(s,float); out=np.empty_like(s)
        for i,v in enumerate(s):
            lo,hi=-1.0,2*np.pi+1.0; tgt=v*L/NG
            for _ in range(80):
                m=(lo+hi)/2
                if S(m)<tgt: lo=m
                else: hi=m
            out[i]=(lo+hi)/2
        return out
    return f
def run(NG,mode,eps=0.0,dn=0.0,dt=0.0):
    th=thfun(NG,mode,eps)
    sig=np.concatenate([(k+0.5)+0.5*GX for k in range(NG)]); wt=np.concatenate([0.5*GW for k in range(NG)])
    Phi=np.array([per(sig,j,NG) for j in range(NG)])
    p=np.stack([np.cos(th(sig)),np.sin(th(sig))],1)
    M=(Phi*wt) @ Phi.T; c=np.linalg.solve(M,(Phi*wt) @ p)
    G=build(NG,c,dn,dt); B=G['B']; sv=np.linalg.svd(B,compute_uv=False)
    tau=G['Xp']/np.hypot(G['Xp'][0],G['Xp'][1]); dL=np.zeros((NG,2))
    for j in range(NG): dL[j]=[np.sum(G['wt']*tau[0]*G['dPhi'][j]),np.sum(G['wt']*tau[1]*G['dPhi'][j])]
    y=np.linalg.solve(B.T,dL.reshape(-1)); kap=G['Mn'].T @ y[:NG]
    return sv.max()/sv.min(),abs(kap-1).max(),abs(y[NG:]).max()
print("道具の行（D の表：N=16 ε=0.17 cond148・κ̃−1 2.51e-5・ς 3.62e-5／N=32 ε=0.17 190・1.76e-9・2.96e-9／ε=0.3 N=16 174・1.61e-3）")
for NG,e in ((16,0.0),(16,0.17),(16,0.3),(32,0.0),(32,0.17),(32,0.3)):
    r=run(NG,'eps',e); print("射影・ε N=%d ε=%.2f：cond=%.0f・max|κ̃−1|=%.2e・max|ς|=%.2e"%((NG,e)+r),flush=True)
for NG in (16,32,64):
    r=run(NG,'rho'); print("射影・ρ N=%d：cond=%.0f・max|κ̃−1|=%.2e・max|ς|=%.2e"%((NG,)+r),flush=True)
