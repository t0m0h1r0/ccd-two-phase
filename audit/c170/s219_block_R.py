# C：3 点の計量で E_Γ の真の支持（窓の端の人工物を除く）と、塊だけの R=(E+ΠE−EΠ)/2 の確認（RW=0・R+Rᵀ=E）
import numpy as np
def build(tv,dl,N=61,cells=3):
    idx=np.arange(-(N//2),N//2+1); n=len(idx)
    Q=np.zeros((n,n));P=np.zeros((n,n))
    for i in range(n):
        for k,v in {-2:1,-1:20,0:48,1:20,2:1}.items():
            if 0<=i+k<n: Q[i,i+k]=v/90
        for k,v in {-2:-1,-1:-8,1:8,2:1}.items():
            if 0<=i+k<n: P[i,i+k]=v/20
    t=tv
    m=[0,t*(1-t)/2,t*(1-t)*(1-2*t)/6,-t**2*(1-t)**2/4,t*(t-1)*(2*t-1)*(3*t**2-3*t-1)/30]
    C=np.array([[m[i+j] for j in range(3)] for i in range(3)]); V=np.array([[1,0,0],[1,1,1],[1,2,4]],float)
    Vi=np.linalg.inv(V); T=Vi.T @ C @ Vi
    # dT/dt（有限差の代わりに記号微分：多項式なので解析的に中心差分 1e-6 で十分→厳密に必要なら sympy）
    def Tof(t):
        m=[0,t*(1-t)/2,t*(1-t)*(1-2*t)/6,-t**2*(1-t)**2/4,t*(t-1)*(2*t-1)*(3*t**2-3*t-1)/30]
        C=np.array([[m[i+j] for j in range(3)] for i in range(3)]); return Vi.T @ C @ Vi
    hh=1e-5; dT=(Tof(t+hh)-Tof(t-hh))/(2*hh)
    z0=int(np.where(idx==0)[0][0])
    H=np.eye(n)*1.0; Hd=np.zeros((n,n))
    for i,k in enumerate(idx):
        H[i,i]=1.0+dl*(1 if k>=1 else (t if k==0 else 0))
    Hd[z0,z0]=-dl
    for p in range(cells):
        for q in range(cells):
            H[z0+p,z0+q]+=dl*T[p,q]; Hd[z0+p,z0+q]+=-dl*dT[p,q]
    E=Q.T @ Hd @ Q-(Q.T @ H @ P+P.T @ H @ Q)
    W=np.stack([np.ones(n),idx.astype(float),idx**2-8/15,idx**3-8/5*idx],1)
    return idx,E,W,Q,P,H
for tv in (0.2,0.5,0.8):
    idx,E,W,Q,P,H=build(tv,10.0)
    inner=(np.abs(idx)<=20)
    rows=[i for i in range(len(idx)) if inner[i] and np.abs(E[i,:][inner]).max()>1e-9]
    lo,hi=idx[min(rows)],idx[max(rows)]
    # 端の人工物：|k|>20 では評価しない。真の支持
    print("t=%.1f：E の非零の節点の範囲（|k|≤20）= [%d,%d]"%(tv,lo,hi))
    B=[i for i in range(len(idx)) if lo-0<=idx[i]<=hi]
    EB=E[np.ix_(B,B)]; WB=W[B][:,:3]          # 3 列（1,x,x²）
    G=WB.T @ WB; Pi=WB @ np.linalg.solve(G,WB.T)
    R=(EB+Pi @ EB-EB @ Pi)/2
    print("   塊 %d 節点：WBᵀEBWB=%.2e・R+Rᵀ−E=%.2e・R·WB=%.2e・‖R‖₂=%.3g・‖E‖₂=%.3g"%(len(B),np.abs(WB.T @ EB @ WB).max(),np.abs(R+R.T-EB).max(),np.abs(R @ WB).max(),np.linalg.norm(R,2),np.linalg.norm(EB,2)))
    print("   塊の外の E の最大（|k|≤20）=",max(np.abs(E[i,:][inner]).max() for i in range(len(idx)) if inner[i] and not (lo<=idx[i]<=hi)))
