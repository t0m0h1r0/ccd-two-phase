import numpy as np
src=open('s259_gap.py').read().split("print(\"E_gap（α")[0]; exec(src)
def run3(N,alpha,off0):
    h=1/N; tau=alpha*h/V; x0=off0*h
    x,w=make(h,[x0,x0+V*tau/2,x0+V*tau]); fx=f(x); nm=lambda v:np.sqrt(np.sum(w*v*v))
    z0=proj(h,x0,x,w,fx); zm=proj(h,x0+V*tau/2,x,w,fx); z1=proj(h,x0+V*tau,x,w,fx)
    r0,rm,r1=fx-z0,fx-zm,fx-z1
    Pm=lambda v:proj(h,x0+V*tau/2,x,w,v); P1=lambda v:proj(h,x0+V*tau,x,w,v)
    gap=nm(P1(v:=(lambda a:a-Pm(a))(z0-2*zm+z1)))
    mv=nm(Pm(z1-z0)); mv_id=nm(Pm(r0-r1)-Pm(z1-z0))
    return gap,2*nm(rm)+nm(r0)+nm(r1),mv,nm(r0)+nm(r1),mv_id
print("E_gap≤2‖r_m‖+‖r0‖+‖r1‖ と ‖P_m(z1−z0)‖=‖P_m(r0−r1)‖≤‖r0‖+‖r1‖：N・α・格子の位置ごと")
mxr1=0;mxr2=0;bad=0;tot=0
for N in (16,32,64):
    for al in (0.05,0.2,0.8,3.2):
        for o in (0.13,0.37,0.61,0.9):
            g,ub,m,ub2,idd=run3(N,al,o); tot+=1; bad+=(g>ub*(1+1e-9))+(m>ub2*(1+1e-9)); mxr1=max(mxr1,g/ub); mxr2=max(mxr2,m/ub2)
print("全 %d 行：不成立 %d・最大比 E_gap/上界=%.3f・最大比 ‖Pm(z1−z0)‖/(‖r0‖+‖r1‖)=%.3f"%(tot,bad,mxr1,mxr2))
