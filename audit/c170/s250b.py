import sys,os; sys.argv=['x']
import runpy,numpy as np
g=runpy.run_path('s250_rho_nodes.py',run_name='lib')
meas=g['meas']
for NG in (16,24,32,48,64,96,128):
    m=meas(NG,'rho',0)
    print("ρ の節点 N=%d：cond(B)=%.0f・max|κ̃(σ)−1|=%.2e・max|ς|=%.2e"%(NG,m['cond'],abs(m['kap']-1).max(),m['vs']),flush=True)
# 離散を替えた行：求積 14→9 点
gg=g['build'].__globals__; gg['GX'],gg['GW']=np.polynomial.legendre.leggauss(9)
for NG in (16,32,64):
    m=meas(NG,'rho',0); print("[求積 9 点] ρ の節点 N=%d：cond(B)=%.0f・max|κ̃(σ)−1|=%.2e"%(NG,m['cond'],abs(m['kap']-1).max()),flush=True)
