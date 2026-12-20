# B 7827817958 の C の次：(i) 最悪の場の比 sup_f E_min(p(f))/E_before（f は ρ-L² の任意の場・p_i=∫_{K_i}ρf・E_before=½‖f‖²_ρ）＝ 1/σ_min(Q_m)²・Q_m=diag(m)^{-1/2}C G^{-1/2}（C：セルの運動量の写像 N×(N+6)・G：基底の ρ-Gram・m_i=∫_{K_i}ρ）。r=1・1e3・1e6・離れた 2 界面・膜 δ=1/8。
# (ii) 制約つきの射影 u_c=argmin‖u−f‖_ρ s.t. Cc=p（p=∫_{K_i}ρf：幾何の輸送の運動量）のエネルギーの比 E(u_c)/E_before と誤差の比 ‖u_c−f‖/‖Pf−f‖（3 つの場）。ノート 179 の空間（ψ＋χ・m=3・N=32）。
import numpy as np, sys, io, contextlib, os
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    from s190_exception12_1d import Space
from numpy.polynomial.legendre import leggauss
G8,W8=leggauss(8)
N=32; m=3
_sp=None
def get_sp():
    global _sp
    if _sp is None: _sp=Space(N)
    return _sp
def basis(x,X,Y):
    sp=get_sp(); v=list(sp.psi(x))
    for s in (X,Y):
        for k in range(1,m+1): v.append(sp.chi(x,s,k))
    return np.array(v)
def pieces(cuts):
    cuts=sorted(set(c%N for c in cuts)); cuts=cuts+[cuts[0]+N]; pts=[];wts=[];mids=[]
    for lo,hi in zip(cuts[:-1],cuts[1:]):
        if hi-lo<1e-13: continue
        mid=0.5*(lo+hi)
        for g,w in zip(G8,W8): pts.append(0.5*(hi-lo)*g+mid); wts.append(0.5*(hi-lo)*w); mids.append(mid)
    return np.array(pts),np.array(wts),np.array(mids)
def geometry(X,Y,r):
    cuts=list(range(N))+[j+0.5 for j in range(N)]+[X,Y]
    pts,wts,mids=pieces(cuts); V=np.array([basis(x,X,Y) for x in pts])
    rho=np.array([r if (X%N<=mm%N<Y%N) else 1.0 for mm in mids]); idx=np.floor(pts+0.5).astype(int)%N
    G=(V*(wts*rho)[:,None]).T @ V; mi=np.array([np.sum((wts*rho)[idx==i]) for i in range(N)])
    C=np.array([[np.sum((wts*rho*V[:,a])[idx==i]) for a in range(V.shape[1])] for i in range(N)])
    return dict(pts=pts,wts=wts,rho=rho,idx=idx,V=V,G=G,m=mi,C=C)
def worst_ratio(g):
    G,C,mi=g['G'],g['C'],g['m']; L=np.linalg.cholesky(G); Qn=np.linalg.solve(L,C.T).T/np.sqrt(mi)[:,None]   # diag(m)^{-1/2} C L^{-T}
    sv=np.linalg.svd(Qn,compute_uv=False); return 1/sv[-1]**2, sv[0], sv[-1]
def constrained(g,fq):
    pts,wts,rho,idx,V,G,C,mi=g['pts'],g['wts'],g['rho'],g['idx'],g['V'],g['G'],g['C'],g['m']
    W=np.sqrt(wts*rho); cP=np.linalg.lstsq(V*W[:,None],fq*W,rcond=1e-14)[0]
    p=np.array([np.sum((wts*rho*fq)[idx==i]) for i in range(N)])
    CGC=C @ np.linalg.solve(G,C.T); lam=np.linalg.solve(0.5*(CGC+CGC.T),C @ cP-p); cC=cP-np.linalg.solve(G,C.T @ lam)
    Ebef=0.5*np.sum(wts*rho*fq**2); EP=0.5*cP @ G @ cP; EC=0.5*cC @ G @ cC
    eP=np.sqrt(np.sum(wts*rho*(V @ cP-fq)**2)); eC=np.sqrt(np.sum(wts*rho*(V @ cC-fq)**2))
    Emin=0.5*p @ np.linalg.solve(0.5*(CGC+CGC.T),p)
    return dict(Ebef=Ebef,EP=EP,EC=EC,Emin=Emin,eP=eP,eC=eC,dp=np.linalg.norm(C @ cP-p)/np.linalg.norm(p),dpC=np.linalg.norm(C @ cC-p)/np.linalg.norm(p))
def job(a):
    name,X,Y,r=a; g=geometry(X,Y,r); wr,smax,smin=worst_ratio(g)
    out=dict(name=name,r=r,worst=wr,smax=smax,smin=smin)
    if name=="離れた 2 界面（X=7.8→8.2 を越える段）":
        # 3 つの場：f=u^n(x−δ)（s207 と同じ）。ここでは n 段の場を直接ρ_{n+1} 上で与える：折れのある場を n+1 の構造に平行移動した解析関数
        sp=get_sp(); res=[]
        for KW in (1,4,8):
            f0=lambda x:1+0.5*np.sin(2*np.pi*KW*x/N)+0.25*np.cos(4*np.pi*KW*x/N)
            fq=np.array([f0(x-0.4)+5.0*sp.bfun(x,X,1)+2.0*sp.bfun(x,Y,2) for x in g['pts']])    # 移流後の折れ（界面に付随）＋滑らかな部分の平行移動
            res.append((KW,constrained(g,fq)))
        out['fields']=res
    return out
if __name__=='__main__':
    cfgs=[]
    for r in (1.0,1e3,1e6):
        cfgs.append(("離れた 2 界面（X=7.8→8.2 を越える段）",8.2,0.726*N+0.4,r))
        cfgs.append(("離れた 2 界面（格子点一致 X=8・Y=24）",8.0,24.0,r))
        cfgs.append(("膜 δ=1/8（X=12.25・Y=12.375：同じセル）",12.25,12.375,r))
    with Pool(9) as p: res=p.map(job,cfgs,chunksize=1)
    with open('s208_worst_field.out','w') as f:
        for o in res:
            f.write("(i) %s r=%g：sup E_min/E_before＝1/σ_min(Q_m)²=%.6g（σ_min=%.4g・σ_max=%.4g）\n"%(o['name'],o['r'],o['worst'],o['smin'],o['smax']))
            for KW,c in o.get('fields',[]):
                f.write("(ii) r=%g KW=%d：E_before=%.6e・E(Pf)/E_b=%.6f・E(u_c)/E_b=%.6f・E_min/E_b=%.6f｜誤差 ‖u_c−f‖/‖Pf−f‖=%.4f（‖Pf−f‖=%.3e）｜運動量のずれ P:%.2e c:%.2e\n"%(o['r'],KW,c['Ebef'],c['EP']/c['Ebef'],c['EC']/c['Ebef'],c['Emin']/c['Ebef'],c['eC']/c['eP'],c['eP'],c['dp'],c['dpC']))
    print("done")
