src=open('s261_ii.py').read().split('print("(ii-M)：E1')[0]
exec(src)
exec(open('s261_ii.py').read().split("def step_M")[1].join(["def step_M",""]).split('print("(ii-M) 動く')[0]) if False else None
src2=open('s261_ii.py').read(); i=src2.index("def step_M"); j=src2.index('print("(ii-M)：E1') 
# step_M is defined after the prints; extract defs only
import re
exec(src2[src2.index("def step_M"):src2.index('print("(ii-M) 動く')].split('print(')[0])
W=length; gW=grad_exact
def bregD(a,b): return W(a)-W(b)-gW(b) @ (a-b)       # D(a,b)
def run(Qk,Kst,c0,y0,tau,nst):
    y1,c1,_,_=step_M(Qk,Kst,0*np.eye(m),c0,y0,tau); ys=[y0,y1]; cs=[c0,c1]; rows=[]; bad=0
    for s in range(nst-1):
        ym1,y0_,cm1,c0_=ys[-2],ys[-1],cs[-2],cs[-1]
        def F(q):
            y=Qk @ q; c1_=(4*c0_-cm1+2*tau*Kst @ y)/3
            return Qk.T @ ((3*y-4*y0_+ym1)/(2*tau)+sig*Kst.T @ gW(c1_))
        q,ok=newton(F,Qk.T @ y0_,tol=1e-12); y=Qk @ q; cn=(4*c0_-cm1+2*tau*Kst @ y)/3
        res=np.abs(F(q)).max()
        if res>1e-10: bad+=1; break
        EG=lambda a,b:0.25*(a @ a+(2*a-b) @ (2*a-b))
        Psi=lambda cp,c: 0.5*W(cp)+0.5*W(c)+gW(cp) @ (cp-c)   # D の式のまま
        R=0.5*bregD(c0_,cn)+0.5*bregD(cm1,c0_)-0.5*(gW(cn)-gW(c0_)) @ (c0_-cm1)
        lhs=EG(y,y0_)+sig*Psi(cn,c0_); rhs=EG(y0_,ym1)+sig*Psi(c0_,cm1)-0.25*(y-2*y0_+ym1) @ (y-2*y0_+ym1)-sig*R
        rows.append((lhs-rhs,R,0.25*(y-2*y0_+ym1) @ (y-2*y0_+ym1),lhs,rhs,E(y,cn)))
        ys.append(y); cs.append(cn)
    return np.array(rows),bad
for tau in (0.0125,0.025,0.05,0.1):
    out=[]
    for tr in range(5):
        Qk,Kst,V,c,y=model(tr); r,bad=run(Qk,Kst,c,y,tau,200)
        Rn=(r[:,1]<0).sum(); ds=np.diff(r[:,3]); 
        out.append((np.abs(r[:,0]).max(),Rn,(ds>1e-13).sum(),r[:,1].min(),bad,(r[:,5].max()-r[0,5])/r[0,5]))
    o=np.array(out); print("τ=%.4f 恒等式残差最大 %.1e／R<0 の歩 %s／E_G+σΨ が増えた歩 %s／打ち切り %s／E の超え %s"%(tau,o[:,0].max(),o[:,1].astype(int).tolist(),o[:,2].astype(int).tolist(),o[:,4].astype(int).tolist(),np.round(o[:,5],5).tolist()),flush=True)
