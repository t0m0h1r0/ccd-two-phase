# C：#482 B 7886493939：(c) の確かめに楕円の行。ρ の経路と弧長の経路で、止まった曲線の κ̃ を測る（界面だけ）。盲検（D の数は読まない）。方式：CCD ではない。C の自前（s249 の build と s250c の L² 射影）。
import sys,os; sys.argv=['x']
import runpy,numpy as np
g=runpy.run_path('s250_rho_nodes.py',run_name='lib'); build=g['build'];per=g['per']
a_=np.sqrt(2)-1
def geom(A,B,al):
    ca,sa=np.cos(al),np.sin(al)
    def X(t): x,y=A*np.cos(t),B*np.sin(t); return np.stack([ca*x-sa*y,sa*x+ca*y],-1)
    def Xt(t): x,y=-A*np.sin(t),B*np.cos(t); return np.stack([ca*x-sa*y,sa*x+ca*y],-1)
    def kap(t): return A*B/(A*A*np.sin(t)**2+B*B*np.cos(t)**2)**1.5
    return X,Xt,kap
def run(NG,A,B,al,path,GXW=None,dn=0.0,dt=0.0):
    X,Xt,kap=geom(A,B,al)
    tt=np.linspace(0,2*np.pi,400001); v=Xt(tt); sp=np.hypot(v[:,0],v[:,1])
    if path=='rho':
        n=np.stack([v[:,1],-v[:,0]],1)/sp[:,None]; w=sp*(1+a_*(2*n[:,0]*n[:,1])**2)
    else: w=sp
    S=np.concatenate([[0],np.cumsum(0.5*(w[1:]+w[:-1])*np.diff(tt))]); L=S[-1]
    # σ→t（節点間隔 1：σ=NG·S/L）
    def t_of(sig): return np.interp((np.asarray(sig)%NG)*L/NG,S,tt)
    GX,GW=(g['GX'],g['GW']) if GXW is None else GXW
    sig=np.concatenate([(k+0.5)+0.5*GX for k in range(NG)]); wt=np.concatenate([0.5*GW for k in range(NG)])
    Phi=np.array([per(sig,j,NG) for j in range(NG)]); P=X(t_of(sig))
    c=np.linalg.solve((Phi*wt) @ Phi.T,(Phi*wt) @ P)
    G=build(NG,c,dn,dt); Bm=G['B']; sv=np.linalg.svd(Bm,compute_uv=False)
    tau=G['Xp']/np.hypot(G['Xp'][0],G['Xp'][1]); dL=np.zeros((NG,2))
    for j in range(NG): dL[j]=[np.sum(G['wt']*tau[0]*G['dPhi'][j]),np.sum(G['wt']*tau[1]*G['dPhi'][j])]
    y=np.linalg.solve(Bm.T,dL.reshape(-1)); kt=G['Mn'].T @ y[:NG]
    ke=kap(t_of(G['sig']))
    return sv.max()/sv.min(),np.abs(kt-ke).max()/ke.max()
if __name__=='__main__':
    print("道具の行（円 a=b=1：s250c の射影の行と一致するか：ρ N=16/32/64 の κ̃−1＝1.3e-1/8.1e-3/2.2e-5・弧長は丸めに近い）")
    for N in (16,32,64):
        print("  円 N=%d：ρ cond=%.0f err=%.2e／弧長 cond=%.0f err=%.2e"%((N,)+run(N,1,1,0.0,'rho')+run(N,1,1,0.0,'arc')),flush=True)
    for al in (0.0,0.3):
        for N in (16,32,64,128):
            r1=run(N,1.25,0.8,al,'rho'); r2=run(N,1.25,0.8,al,'arc')
            print("楕円 a=1.25 b=0.8 α=%.1f N=%d：ρ cond=%.0f err=%.2e／弧長 cond=%.0f err=%.2e／比 ρ/弧長=%.1f"%(al,N,r1[0],r1[1],r2[0],r2[1],r1[1]/r2[1]),flush=True)
    # 離散を替えた行：求積 14→9
    GX9,GW9=np.polynomial.legendre.leggauss(9); g['build'].__globals__['GX']=GX9; g['build'].__globals__['GW']=GW9
    for N in (32,64):
        r1=run(N,1.25,0.8,0.3,'rho',(GX9,GW9)); r2=run(N,1.25,0.8,0.3,'arc',(GX9,GW9))
        print("[求積 9 点] 楕円 α=0.3 N=%d：ρ err=%.2e／弧長 err=%.2e"%(N,r1[1],r2[1]),flush=True)
