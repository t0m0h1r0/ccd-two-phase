# C：#482 B 7887599002：D 7886885094 3 節の止まった曲線の置き方の B の側：円・ρ の節点・法線の乗数の位相 ϕ の規則つきの cond(B)・最小特異値・半径 3 つ・円の中心の格子に対する位置を走査。方式：CCD ではない。C の自前の対の形（s249 の build と同じ式）。
import sys,os; sys.argv=['x']
import runpy,numpy as np
g=runpy.run_path('s250_rho_nodes.py',run_name='lib'); per=g['per'];GX=g['GX'];GW=g['GW']
a_=np.sqrt(2)-1
S=lambda t: t*(1+a_/2)-a_*np.sin(4*t)/8
def bis(f,lo,hi):
    for _ in range(70):
        m=(lo+hi)/2
        if f(m)<0: lo=m
        else: hi=m
    return (lo+hi)/2
def thfun(NG):
    L=S(2*np.pi)
    def f(s):
        s=np.asarray(s,float); out=np.empty_like(s)
        for i,v in enumerate(s%NG): out[i]=bis(lambda t:S(t)-v*L/NG,-0.1,2*np.pi+0.1)
        return out+2*np.pi*np.floor(np.asarray(s,float)/NG)
    return f
def frac(x): return x-np.floor(x)
def run(NG,cx,cy,rule,const=None):
    R=NG/(2*np.pi*(1+a_/2)); th=thfun(NG)
    sig=np.concatenate([(k+0.5)+0.5*GX for k in range(NG)]); wt=np.concatenate([0.5*GW for k in range(NG)])
    Phi=np.array([per(sig,j,NG) for j in range(NG)]); dPhi=np.array([per(sig,j,NG,1) for j in range(NG)])
    p=np.stack([cx+R*np.cos(th(sig)),cy+R*np.sin(th(sig))],1)         # 曲線（円・格子 h=1）
    M=(Phi*wt) @ Phi.T; c=np.linalg.solve(M,(Phi*wt) @ p)                  # 射影で c
    X=c.T @ Phi; Xp=c.T @ dPhi; Nv=np.vstack([Xp[1],-Xp[0]])
    # 節点（c を節点値とみなした位置 X(j)）の位相：特別な弧（θ=iπ/4）に最も近い節点
    xj=np.array([cx+R*np.cos(th(np.array([float(j)]))[0]) for j in range(NG)]); yj=np.array([cy+R*np.sin(th(np.array([float(j)]))[0]) for j in range(NG)])
    thj=np.arctan2(yj-cy,xj-cx)%(2*np.pi)
    phis=[];idxs=[]
    for i in range(8):
        ang=i*np.pi/4; d=np.abs(((thj-ang+np.pi)%(2*np.pi))-np.pi); j=int(np.argmin(d)); idxs.append(j)
        t=np.array([-np.sin(ang),np.cos(ang)])                         # 接線の向き
        coord=xj[j]*t[0]*np.sign(t[0]+1e-12)*(abs(t[0])>1e-9)*(abs(t[1])>1e-9)  # placeholder
        if abs(t[0])<1e-9: co=yj[j]          # 接線が y 向き：座標 y
        elif abs(t[1])<1e-9: co=xj[j]        # 接線が x 向き：座標 x
        elif t[0]*t[1]<0: co=xj[j]+yj[j]     # 接線 (−1,1)：座標 x+y 一定…沿う座標は x−y；ここは沿う座標を取る
        else: co=xj[j]-yj[j]
        # 接線に沿う座標：(−1,1) なら x+y は一定なので沿う座標は x−y（符号は問わない）
        if abs(t[0])>1e-9 and abs(t[1])>1e-9: co=(xj[j]-yj[j]) if t[0]*t[1]<0 else (xj[j]+yj[j])
        s0=frac(co); ph=(0.5-s0+0.5)%1.0-0.5; phis.append(np.clip(ph,-0.25,0.25))
    # ϕ(σ)：特別な節点の間を余弦で補間（周期）
    def phi_of(sg):
        sg=np.asarray(sg,float)%NG; out=np.zeros_like(sg); ij=np.array(idxs,float)
        order=np.argsort(ij); ij=ij[order]; pv=np.array(phis)[order]
        for q,s in enumerate(sg):
            k=np.searchsorted(ij,s,side='right')-1; a=ij[k%8]; b=ij[(k+1)%8]; pa=pv[k%8]; pb=pv[(k+1)%8]
            if k+1>=8: b+=NG
            if k<0: a-=NG; k=7;
            u=(s-a)/(b-a) if b!=a else 0.0; out[q]=pa+(pb-pa)*(1-np.cos(np.pi*u))/2
        return out
    if rule=='rule': ph=phi_of(sig)
    elif rule=='const': ph=np.full_like(sig,const)
    else: ph=np.zeros_like(sig)
    gs=sig-ph
    Mn=np.array([per(gs,m,NG) for m in range(NG)]); Mt=np.array([per(sig,m,NG) for m in range(NG)])
    B=np.zeros((2*NG,2*NG))
    for m in range(NG):
        for j in range(NG):
            B[m,2*j:2*j+2]=[np.sum(wt*Mn[m]*Phi[j]*Nv[0]),np.sum(wt*Mn[m]*Phi[j]*Nv[1])]
            B[NG+m,2*j:2*j+2]=[np.sum(wt*Mt[m]*Phi[j]*Xp[0]),np.sum(wt*Mt[m]*Phi[j]*Xp[1])]
    sv=np.linalg.svd(B,compute_uv=False); return sv.max()/sv.min(),sv.min(),np.array(phis)
if __name__=='__main__':
    print("道具の行：ϕ≡0（位相なし）の cond（s250c の ρ の行：126・158・178）と ϕ≡1/2（特異のはず）")
    for NG in (16,32,64):
        r0=run(NG,0.3,0.45,'zero'); rh=run(NG,0.3,0.45,'const',0.5)
        print("  N_Γ=%d：ϕ=0 cond=%.0f・ϕ=1/2 cond=%.2e"%(NG,r0[0],rh[0]),flush=True)
    offs=[(a,b) for a in (0.0,0.25,0.5,0.75) for b in (0.0,0.25,0.5,0.75)]+[(0.31,0.57),(0.82,0.13)]
    print("中心 (cx,cy) を 18 通り走査：ϕ の規則つき／ϕ=0 の cond(B)・最小特異値（最悪＝最大 cond・最小 s_min）")
    for NG in (16,32,64):
        rr=[run(NG,a,b,'rule') for a,b in offs]; zz=[run(NG,a,b,'zero') for a,b in offs]
        print(" N_Γ=%d：規則 cond=%.0f〜%.0f（s_min 最小 %.2e）／ϕ=0 cond=%.0f〜%.0f（s_min 最小 %.2e）"%(NG,min(r[0] for r in rr),max(r[0] for r in rr),min(r[1] for r in rr),min(r[0] for r in zz),max(r[0] for r in zz),min(r[1] for r in zz)),flush=True)
        ph=np.array([r[2] for r in rr]); print("    ϕ_i の範囲 %.3f〜%.3f・|ϕ|=1/4 に張り付いた特別な弧の割合 %.2f"%(ph.min(),ph.max(),np.mean(np.abs(ph)>0.2499)))
