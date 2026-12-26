import numpy as np
rng=np.random.default_rng(5); n=6
M=rng.standard_normal((n,n)); J=M @ M.T/n+0.5*np.eye(n)
Om=rng.standard_normal((n,n)); Om=(Om-Om.T)*0.8   # 非対称な力
def F(c): return Om @ c+0.4*np.sin(Om @ c+1.0)
def Pi(g,f): return f-g*(g @ f)/(g @ g)
def A(c): return 0.5*c @ J@c
c_init=rng.standard_normal(n)
def run(tau,T,mode,fix=0):
    c=c_init.copy(); N=int(round(T/tau)); out=[A(c)]; ct=None
    for k in range(N):
        if mode=='P1': ct=c+tau/2*Pi(J @ c,F(c))
        elif mode=='mirror':
            if ct is None: ct=c+tau/2*Pi(J @ c,F(c))
        elif mode=='exact': ct=None
        cn=c+tau*Pi(J @ c,F(c)) if ct is None else None
        if mode=='exact':
            g=lambda cm: c+tau*Pi(J @ cm,F(cm))   # 厳密な中点：c_m=(c+c1)/2、c̃_m=c_m
            c1=c.copy()
            for _ in range(200):
                c1=c+tau*Pi(J @ ((c+c1)/2),F((c+c1)/2))
        else:
            cm_t=ct
            c1=c.copy()
            for it in range(200): 
                c1=c+tau*Pi(J @ cm_t,F((c+c1)/2))
            for r in range(fix):
                cm_t=(c+c1)/2
                for it in range(200): c1=c+tau*Pi(J @ cm_t,F((c+c1)/2))
        if mode=='mirror': ct=2*c1-ct   # c̃^{n+1}（歩の頭の予測）… c̃_m は ct そのもの扱い
        c=c1; out.append(A(c))
    return np.array(out)
T=60
for mode,fix in (('P1',0),('P1',1),('mirror',0),('exact',0)):
    res=[]
    for tau in (0.1,0.05,0.025):
        a=run(tau,T,mode,fix); d=a-a[0]; t=np.arange(len(a))*tau
        slope=np.polyfit(t,d,1)[0]; res.append((tau,np.abs(d).max(),slope))
    print(mode,fix,["τ=%.3f max|ΔA|=%.2e slope=%.2e"%r for r in res], "次数(slope)",[round(np.log2(abs(res[i][2]/res[i+1][2])),2) if res[i+1][2]!=0 else None for i in range(2)])
print("窓ごとの平均 ΔA（P1・T=240）：増えるなら積もり")
T=240
for tau in (0.1,0.05):
    a=run(tau,T,'P1',0); d=a-a[0]; k=len(d)//4
    print(tau,[ "%.2e"%d[i*k:(i+1)*k].mean() for i in range(4)], "傾き/時間=%.2e"%(np.polyfit(np.arange(4),[d[i*k:(i+1)*k].mean() for i in range(4)],1)[0]/(T/4)))
