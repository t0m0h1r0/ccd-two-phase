# 定理1の4〜7を、線 lam(θ)・l0(θ0)・u(‖Σθ^U‖) で閉じた余り
def rem(lam,l0,u):
    q=(2-lam)-(2-l0)*6*l0*lam; e=1+6*l0*(2-l0)+3*lam*q; return q,1.5*q-1-u/2*e,1.5*(2-l0)-1-u/2*e
print("known 1/8 (1.168,1.432):",rem(.125,.125,.25))
for l in (1/6,.2,.218,.22,.25): print("D2",l,rem(l,l,2*l))
for l,l0 in ((.5,.01),(.5,.02),(.5,.05),(.55,.01),(.6,.01)): print("split",l,l0,rem(l,l0,l+l0))
print("45 best: U side 1/3",[ (l,rem(l,.01,l/3+.01)[1:]) for l in (.8,.85,.9)])
import u as V
for nm,t in (("1/8",.125),("1/5",.2),("1/2",.5),("top(θ=μ,1)",2.)):
    for lab,c in (("45",2.8e4),("V",1.5e6)):
        d=(t/2/c)**(1/3); print(nm,lab,"D/h %.4f N(U=1) %.0f T %.0f A %.0f  gain %.2f"%(d,1.8/d,1.8*V.U["T"][0]/d,1.8*V.U["A"][0]/d,(t/.125)**(1/3)), "dir: T %.0f A %.0f A0(45:.99,ax:.8) %.0f"%(1.8*V.U["T"][3 if lab=="45" else 4]/d,1.8*V.U["A"][3 if lab=="45" else 4]/d,1.8*(.99 if lab=="45" else .8)/d))
