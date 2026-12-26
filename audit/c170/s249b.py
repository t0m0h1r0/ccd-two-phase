import sys; sys.argv=[sys.argv[0]]
exec(open('s249_pair_form.py').read().split("if __name__=='__main__':")[0])
import numpy as np
# 直線（鋸歯の確認）と円：乗数のずれ (δn,δt) ごとの B の最小特異値
for NG in (16,32):
    cl=np.stack([np.arange(NG,dtype=float),np.zeros(NG)],1)      # 直線 X=(σ,0)（周期は NG なので「閉じた直線」ではなく Bloch の確認用：x の周期性は 1 周で X(σ+NG)=X+NG）
    c=circle(NG,NG/8,0.0)
    for (dn,dt) in ((0,0),(0.5,0),(0.5,0.5),(0,0.5),(0.25,0.25)):
        G=build(NG,c,dn,dt); sv=np.linalg.svd(G['B'],compute_uv=False)
        print("円 N_Γ=%d (δn,δt)=(%s,%s)：B の最小特異値/最大=%.2e/%.2e  条件数=%.2e"%(NG,dn,dt,sv.min(),sv.max(),sv.max()/max(sv.min(),1e-300)),flush=True)
# 直線の symbol（法線の行＝φ̃(σ−j−δ) と φ̃(σ−j) の交差相関の Bloch 記号）
def sym(dl,th):
    s=0
    for k in range(-8,9):
        g=np.sum(GW*0.0)  # placeholder
    return None
ks=np.arange(12)
sig=np.concatenate([(k+0.5)+0.5*GX for k in range(-6,6)]); wt=np.concatenate([0.5*GW for k in range(-6,6)])
for dl in (0.0,0.5,0.25):
    g=np.array([np.sum(wt*phi(sig-k-dl)*phi(sig)) for k in range(-8,9)])
    for th in (0.0,np.pi/2,np.pi):
        z=sum(g[i]*np.exp(1j*th*(i-8)) for i in range(17))
        print("直線の法線の行の記号 δ=%s θ=%.2f：|G|=%.3e"%(dl,th,abs(z)),flush=True)
