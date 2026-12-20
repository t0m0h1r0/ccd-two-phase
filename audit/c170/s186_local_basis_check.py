# S1（ノート 179・B 7798557886）：局所基底の厳密な確かめ。方式：CCD（ライブラリの内部の 2 行・係数そのまま：1 階 p=hu′・2 階 q=h²u″ を 1 つの陰な連立で）＋五次エルミート再構築 R_h。周期・一様・N=16 の小さい行列＋記号。
import numpy as np, sys
sys.path.insert(0,'.')
from s172_closure_alpha import herm_coef, build_AB
N=16
# 1. 記号：A(κ)(ζ1,ζ2)ᵀ=b(κ) を解いた ζ と、ノートの κ₁=9s(c+4)/q・κ₂=3(1−c)(19+11c)/q（ζ1=iκ₁・ζ2=−κ₂）
dmax=0
for kap in np.linspace(0.01,np.pi,200):
    e=np.exp(1j*kap); em=1/e; c=np.cos(kap); s=np.sin(kap)
    a11=1+7/16*(e+em); a12=(em-e)/16; b1=15/16*(e-em); a21=9/8*(e-em); a22=1-(e+em)/8; b2=3*(e-2+em)
    det=a11*a22-a12*a21; z1=(b1*a22-a12*b2)/det; z2=(a11*b2-a21*b1)/det
    q=2*c*c+20*c+23; k1=9*s*(c+4)/q; k2=3*(1-c)*(19+11*c)/q
    dmax=max(dmax,abs(z1-1j*k1),abs(z2+k2))
print("(1) 記号：|ζ1−iκ₁|・|ζ2+κ₂| の最大（κ∈[0.01,π]）= %.2e"%dmax)
# 2. Q の記号 q/45
cs=np.cos(np.linspace(0,np.pi,2001)); qv=2*cs**2+20*cs+23
print("(2) Q の記号 (24+20c+cos2κ)/45 = (2c²+20c+23)/45：恒等式の最大差 %.1e・範囲 [%.6f, %.6f]（1/9=%.6f）・cond₂(Q)=%.6f"%(np.abs((24+20*cs+np.cos(2*np.arccos(cs)))-qv).max(),qv.min()/45,qv.max()/45,1/9,qv.max()/qv.min()))
# 3. 行列：Q・D₁Q・D₂Q の厳密なステンシル
A,B=build_AB(N); Z=-np.linalg.solve(A,B); D1=Z[0::2]; D2=Z[1::2]
S=np.roll(np.eye(N),1,axis=1); Si=np.roll(np.eye(N),-1,axis=1)
Q=(24*np.eye(N)+10*(S+Si)+(S @ S+Si @ Si)/2)/45
def stencil(Mx,width=5):
    row=Mx[N//2]; return [row[(N//2+k)%N] for k in range(-width,width+1)]
for nm,Mx,pred in (("Q",Q,[1/90,10/45,48/90,10/45,1/90]),("D₁Q",D1 @ Q,[-0.05,-0.4,0,0.4,0.05]),("D₂Q",D2 @ Q,[0.18333333333333,0.26666666666667,-0.9,0.26666666666667,0.18333333333333])):
    st=stencil(Mx); nz=[(k-5,round(v,12)) for k,v in enumerate(st) if abs(v)>1e-12]
    pr=np.zeros(11); pr[3:8]=pred
    print("(3) %s の非零のステンシル（中心からの距離: 値）：%s｜予測の式との最大差 %.1e｜幅 ±%d"%(nm,nz,np.abs(np.array(st)-pr).max(),max(abs(k) for k,_ in nz)))
# 4. φ̃_i=R_h Q e_i：支持・Σφ̃_i=1・span
Psi=np.zeros((3*N,N)); Psi[0::3]=np.eye(N); Psi[1::3]=D1; Psi[2::3]=D2
def eval_field(coefs_u,xq):   # 周期の区間ごとの五次エルミート（h=1 の単位：x in [0,N)）
    out=np.zeros(len(xq))
    for n,x in enumerate(xq):
        j=int(np.floor(x))%N; t=x-np.floor(x); jp=(j+1)%N
        d=(coefs_u[3*j],coefs_u[3*j+1],coefs_u[3*j+2],coefs_u[3*jp],coefs_u[3*jp+1],coefs_u[3*jp+2])
        cf=herm_coef(*d); out[n]=sum(cf[p]*t**p for p in range(6))
    return out
xq=np.linspace(0,N,N*20,endpoint=False)
i0=N//2; phi=eval_field(Psi @ Q[:,i0],xq)
nzx=xq[np.abs(phi)>1e-13]; 
print("(4) φ̃_i（i=%d）の支持：x∈[%.3f, %.3f]（予測 [i−3,i+3]=[%d,%d]）・最大 |φ̃|=%.3f"%(i0,nzx.min(),nzx.max(),i0-3,i0+3,np.abs(phi).max()))
tot=sum(eval_field(Psi @ Q[:,i],xq) for i in range(N)); print("    Σ_iφ̃_i−1 の最大 = %.2e"%np.abs(tot-1).max())
Pq=Psi @ np.linalg.pinv(Psi); r=np.linalg.norm((np.eye(3*N)-Pq) @ (Psi @ Q))
sv=np.linalg.svd(Q,compute_uv=False); print("    span：‖(I−P_Ψ)ΨQ‖=%.1e（range(ΨQ)⊂range(Ψ)）・rank(ΨQ)=%d（=N=%d）・σ_min(Q)=%.6f・σ_max(Q)=%.6f"%(r,np.linalg.matrix_rank(Psi @ Q),N,sv.min(),sv.max()))
# 5. 五次 B スプラインとの違い：節点の値 (1,26,66,26,1)/120 と Q の (1,20,48,20,1)/90
print("(5) Q の節点の値 (1,20,48,20,1)/90=%s・五次 B スプライン (1,26,66,26,1)/120=%s"%(np.round(np.array([1,20,48,20,1])/90,6),np.round(np.array([1,26,66,26,1])/120,6)))
