import numpy as np,sys
exec(open('s258b.py').read().split("print(\"N  |")[0])
def qset(h,x0):
    k0=int(np.floor(-x0/h))-6; k1=int(np.ceil((W-x0)/h))+6
    kn=sorted(set([0.0,W]+[x0+k*h for k in range(k0,k1) if 0<x0+k*h<W])); xs=[];ws=[]
    for a,b in zip(kn[:-1],kn[1:]): xs.append(0.5*(b+a)+0.5*(b-a)*GX); ws.append(0.5*(b-a)*GW)
    return np.concatenate(xs),np.concatenate(ws)
def idxset(h,x0): 
    k0=int(np.floor(-x0/h))-6; k1=int(np.ceil((W-x0)/h))+6
    return [k for k in range(k0,k1+1) if (k*h+x0<W) and ((k+4)*h+x0>0)]
def mats(h,x0,idx,x,w):
    Bm=np.array([bs(0,(x-x0)/h-k) for k in idx]); dBm=np.array([dbs(0,(x-x0)/h-k)/h for k in idx])
    nrm=np.sqrt(np.sum(Bm*Bm*w,1)); Bm=Bm/nrm[:,None]; dBm=dBm/nrm[:,None]    # 正規化した基底
    G=(Bm*w) @ Bm.T; D=(Bm*w) @ dBm.T           # D_ji=⟨B_j,B_i'⟩（x についての微分）
    c=np.linalg.solve(G,(Bm*w) @ f(x)); Fz=None
    # z'（時刻 t の x0 についての微分）：G c'=−(d/dx0)…  s258b と同じ式（正規化基底で）
    dG=-(dBm*w) @ Bm.T-(Bm*w) @ dBm.T; db=-(dBm*w) @ f(x); dc=np.linalg.solve(G,db-dG @ c)
    zd=dc @ Bm-c @ dBm; Pz=np.linalg.solve(G,(Bm*w) @ zd) @ Bm
    F=(Bm*w) @ zd
    return G,D,F,Bm,Pz
def run(N,nper,steps_per=100):
    h=1.0/N; Th=h/V; off=0.37*h; nst=nper*steps_per; dt=Th/steps_per
    idx_prev=idxset(h,off); b={k:0.0 for k in idx_prev}; out=[]; pz2=0.0
    for s in range(nst):
        t=s*dt; xm=off+V*(t+dt/2); x,w=qset(h,xm); idx=idxset(h,xm)
        G,D,F,Bm,Pz=mats(h,xm,idx,x,w)
        nrm=np.sqrt(np.array([np.sum(bs(0,(x-xm)/h-k)**2*w) for k in idx]))     # 正規化の係数：b は正規化基底の係数
        # 前の係数（正規化は時刻で変わるので、関数として写す：前の b は関数の係数＝正規化済みの値を使うと不連続。関数値で受け渡す）
        if s==0: b0=np.zeros(len(idx))
        else:
            b0=np.array([bprev_fun(k) for k in idx])
        A=G-0.5*dt*V*D; rhs=(G+0.5*dt*V*D) @ b0+dt*F
        b1=np.linalg.solve(A,rhs)
        # 関数 e の x0 に依らない保存のための写像：係数を未正規化に戻して保存（B_k の係数）
        bprev_unn={k:b1[i]/nrm[i] for i,k in enumerate(idx)}
        def mk(bu): return lambda k: bu.get(k,0.0)
        # 次の刻みの正規化に合わせるため bprev_fun は未正規化の係数×その時刻の正規化
        bprev_fun=None
        nxt_x0=off+V*(t+dt*1.5); xn,wn=qset(h,nxt_x0)
        nn={k:np.sqrt(np.sum(bs(0,(xn-nxt_x0)/h-k)**2*wn)) for k in idxset(h,nxt_x0)}
        bprev_fun=(lambda bu,nn: (lambda k: bu.get(k,0.0)*nn.get(k,1.0)))(bprev_unn,nn)
        e=b1 @ Bm; en=np.sqrt(np.sum(w*e*e)); pz2+=np.sum(w*Pz*Pz)*dt
        if (s+1)%steps_per==0: out.append((en,np.sqrt(pz2/((s+1)*dt))))
    return h,Th,out
for N in (16,32):
    for sp in (100,200):
        h,Th,out=run(N,6,sp)
        print("N=%d 刻み h/%dV："%(N,sp)+" ".join("n=%d R=%.3f e=%.2e"%(i+1,en/((i+1)*Th*pr),en) for i,(en,pr) in enumerate(out)),flush=True)
