import sys,os; sys.argv=['x']
import runpy,numpy as np
g=runpy.run_path('s249_pair_form.py',run_name='lib'); build=g['build'];circle=g['circle']
print("円の対の形 B：形の節点に対する乗数のずれ (δ_s^n,δ_s^t) ごとの条件数・最小特異値。格子に対するずれは (δn,δt)=(δ_s^n+s0, δ_s^t+s0)（s0＝形の節点の格子に対する位置）")
for NG in (16,32,64):
    for eps in (0.0,0.17):
        c=circle(NG,NG/8,eps); row=[]
        for dn,dt in ((0,0),(0.5,0.5),(0.5,0),(0.25,-0.25),(-0.25,0.25),(0.25,0.25),(0.4,-0.1),(0.5,-0.5)):
            sv=np.linalg.svd(build(NG,c,dn,dt)['B'],compute_uv=False); row.append("(%g,%g):cond=%.3g/smin=%.1e"%(dn,dt,sv.max()/sv.min(),sv.min()))
        print(" N_Γ=%d ε=%.2f："%(NG,eps)+"  ".join(row),flush=True)
