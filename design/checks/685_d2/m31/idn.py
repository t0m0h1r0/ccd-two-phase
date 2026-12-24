# 等式の検算：b = Σ_K[ℓ_K(|p_w|²) − ℓ_K(|r|²) − ℓ_K(1)|v̄|²] + ‖Ev‖²（任意の ℓ_K、離散の点、スカラー）
import numpy as np
rng=np.random.default_rng(1)
n=60;xn=np.sort(rng.random(n));Mp=rng.random(n)+.2          # 新しい点
v=lambda x:np.sin(5*x)+np.abs(x-.4)**3*20+2.5
for unit in (True,False):
    # 新しい側の和 = Σ_K∫_K f と読む：K ごとの「積分」I_K を新しい点の分け方で作る
    nk=6;lab=np.minimum((xn*nk).astype(int),nk-1)
    b_dir=-0.;E=np.zeros(n);rhs=0.;old=0.;mom=0.
    vn=v(xn)
    for K in range(nk):
        i=lab==K;P=np.abs(xn-(K+.5)/nk)<.25
        xo=(K+rng.random(7))/nk;mo=rng.random(7);A=Mp[i].sum()
        mo*=A/mo.sum()*(1 if unit else 1.03)
        ell=lambda f:(mo*f(xo)).sum()-(Mp[i]*f(xn[i])).sum()
        G=np.sqrt(Mp[P])[:,None]*np.vander(xn[P]-xn[P].mean(),3,increasing=True)
        Q,Rr=np.linalg.qr(G);Ri=np.linalg.inv(Rr);x0=xn[P].mean()
        q=lambda x:np.vander(x-x0,3,increasing=True)@Ri
        co=q(xn[P]).T@(Mp[P]*vn[P]);vb=(Mp[P]*vn[P]).sum()/Mp[P].sum()
        c0=q(xn[P]).T@(Mp[P]*vb)
        p=lambda x:q(x)@co;pw=lambda x:p(x)-vb;r=lambda x:v(x)-p(x)
        amp=np.array([ell(lambda x,a=a:q(x)[:,a]*(v(x)-vb)) for a in range(3)])
        E[P]+=q(xn[P])@amp
        rhs+=ell(lambda x:pw(x)**2)-ell(lambda x:r(x)**2)-ell(lambda x:0*x+1)*vb**2
        old+=(mo*v(xo)**2).sum();mom+=(mo*v(xo)).sum()-ell(lambda x:0*x+1)*vb
    b=(Mp*(vn+E)**2).sum()-old;rhs+=(Mp*E*E).sum()
    print('ℓ(1)=0' if unit else 'ℓ(1)≠0','b %.12f 右辺 %.12f 差 %.1e  運動量の差 %.1e'%(b,rhs,b-rhs,(Mp*(vn+E)).sum()-mom))
