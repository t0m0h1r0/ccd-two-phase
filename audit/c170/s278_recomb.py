exec(open('s277_circ.py').read().split('print("円の運動学')[0])
import numpy as np
def S_of(N):
    D=np.eye(N)-np.roll(np.eye(N),1,axis=1)    # (Dg)_m=s_m−s_{m+1} の形（循環）
    return np.linalg.pinv(D,rcond=1e-10)
def cond_rows(N,mode):
    B=Bmat(N,0,0.5); Hn=B[:N+1]; Hg=B[N+1:]
    S=S_of(N)
    if mode=='S1': Hg=S @ Hg
    if mode=='S2': Hg=S @ (S @ Hg)
    M=np.vstack([Hn,Hg]); sv=np.linalg.svd(M,compute_uv=False)
    # 拘束の行は 1 本分従属（和が 0）：2N 個の特異値のうち最小
    return sv[0]/sv[2*N-1],sv[2*N-1],sv[0]
print("条件数（最大/最小の特異値、2N 個のうち）：元／和 1 回／和 2 回（S＝差分の擬似逆、rcond=1e-10 固定）")
for N in (64,128,256,512):
    r=[cond_rows(N,m) for m in ('orig','S1','S2')]
    print("N=%d 元 %.2e（最小 %.2e）／和1回 %.2e（最小 %.2e）／和2回 %.2e（最小 %.2e）"%(N,r[0][0],r[0][1],r[1][0],r[1][1],r[2][0],r[2][1]),flush=True)
# Π の不変
N=64; B=Bmat(N,0,0.5); Hn=B[:N+1]; Hg=B[N+1:]; S=S_of(N)
def proj(M): 
    U,s,Vt=np.linalg.svd(M,full_matrices=False); k=(s>1e-10*s[0]).sum(); V=Vt[:k].T; return V @ V.T
P0=proj(np.vstack([Hn,Hg])); P2=proj(np.vstack([Hn,S @ (S @ Hg)])); P1=proj(np.vstack([Hn,S @ Hg]))
print("行空間の射影の差（Π の不変）：元 vs 和2回 %.1e／元 vs 和1回 %.1e／階数 %d %d %d"%(np.abs(P0-P2).max(),np.abs(P0-P1).max(),round(np.trace(P0)),round(np.trace(P1)),round(np.trace(P2))))
# SΔ=I−11ᵀ/N
D=np.eye(N)-np.roll(np.eye(N),1,axis=1); print("SΔ−(I−11ᵀ/N)：%.1e"%np.abs(S_of(N) @ D-(np.eye(N)-np.ones((N,N))/N)).max())
# 敷居に依る：rcond を既定にした時
S_def=np.linalg.pinv(D); print("既定の rcond の S の最大成分 %.2e（固定 1e-10：%.2e）"%(np.abs(S_def).max(),np.abs(S_of(N)).max()))
