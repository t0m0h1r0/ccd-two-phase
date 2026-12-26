src=open('s272_multi.py').read()
exec(src.split('print("気泡 2 つ')[0])
def vnormal_shift(c):   # d=M⁻¹∇A（頂点ごと：∇A の各頂点成分を、その頂点の隣り合う辺の長さの半分の和で割る）
    P=c.reshape(n,2); g=np.zeros_like(P)
    A_=Jm @ c; g=A_.reshape(n,2)               # ∇A=J c（A=½cᵀJc）
    e=np.hypot(*(np.roll(P,-1,0)-P).T); mass=0.5*(e+np.roll(e,1))
    return (g/mass[:,None]).reshape(-1)
print("d の規則（一様な法線のずらし）の p, q と実根の条件（単一の 8 角形・乱数の形 200 個）")
rr=np.random.default_rng(7); worst=[];bad=0
for t in range(200):
    c=(3*np.stack([np.cos(2*np.pi*np.arange(n)/n),np.sin(2*np.pi*np.arange(n)/n)],1)).reshape(-1)*(1+0.3*rr.random())+0.4*rr.standard_normal(m)
    A0=Aof(c); 
    if A0<=0: c=c.reshape(n,2)[::-1].reshape(-1); A0=Aof(c)
    d=vnormal_shift(c); L=length(c); p=(Jm @ c) @ d; q=d @ Jm @ d
    for frac in (+0.3,-0.3,+0.9):     # δ=frac·A0（正＝面積が増えていて取り除く）
        dl=frac*A0; disc=p*p-2*q*dl
        if disc<0: bad+=1
    worst.append((p/L,q/(2*np.pi),L*L/(4*np.pi*A0)))
w=np.array(worst); print("  p/L：%.3f〜%.3f／q/2π：%.3f〜%.3f／L²/(4πA)：%.3f〜%.3f／実根が無かった (形,δ) %d/600"%(w[:,0].min(),w[:,0].max(),w[:,1].min(),w[:,1].max(),w[:,2].min(),w[:,2].max(),bad))
# 2 気泡：d を一様な法線のずらしにすると、乱数の d で落ちた Newton が落ちなくなるか
print("2 気泡・気泡ごと λ_i・d_i=一様な法線のずらし：Newton 失敗と恒等式（12 本×5 歩）")
for tau in (0.05,0.2):
    wi=0;wE=-1e9;fail=0;tot=0
    for tr in range(12):
        Qk,K,V,c,y,r=mk(tr)
        for s in range(5):
            D=[np.where((np.arange(M)//m)==i,np.concatenate([vnormal_shift(c[j*m:(j+1)*m]) for j in range(nb)]),0.0) for i in range(nb)]
            y1,c1,ym,ok=step(Qk,K,V,c,y,tau,D,'each')
            if not ok: fail+=1; break
            a0,a1=Ai(c),Ai(c1); wi=max(wi,np.abs(a1-a0).max()/a0.min()); tot+=1
            wE=max(wE,(E2(y1,c1)-(E2(y,c)-tau*ym @ V@ym))/abs(E2(y,c))); y,c=y1,c1
    print("  τ=%.2f：歩 %d・Newton 失敗 %d・気泡ごとの面積 %.1e・エネルギー不等式 %.1e"%(tau,tot,fail,wi,wE),flush=True)
