# 段 1 の通し検査：周期 N=32・2 つの界面（s1・s2）・各区間は次数 5 の多項式（乱数）。C_Γ は J_k（跳びの微分）だけから作り、
# A z = B u + C_Γ を全体で解いて、片側の厳密な z（各節点の属する区間の多項式の微分）との差を見る。方式：ライブラリの CCD の係数・一様な格子。
import numpy as np, sys
sys.path.insert(0,'.')
from s165_known_jump import C_direct_window
from numpy.polynomial import polynomial as Pn
from math import factorial
rng=np.random.default_rng(3); N=32; h=1/N
def solve(th1,th2,k1=6,k2=22,corr=True):
    s1=(k1+th1)*h; s2=(k2+th2)*h
    pa=rng.normal(size=6); pb=rng.normal(size=6)            # 局所座標 (x−s) の冪の係数
    # P_A：[s1,s2)・P_B：[s2,s1+1)。それぞれ自分の基準点 s1・s2 まわりの多項式
    fa=lambda x:Pn.polyval(x-s1,pa); fb=lambda x:Pn.polyval(x-s2,pb)
    dfa=lambda x,o:Pn.polyval(x-s1,Pn.polyder(pa,o) if o else pa); dfb=lambda x,o:Pn.polyval(x-s2,Pn.polyder(pb,o) if o else pb)
    xs=np.arange(N)*h; inA=(xs>=s1-1e-15)&(xs<s2-1e-15)
    u=np.where(inA,fa(xs),fb(np.where(xs<s1,xs,xs)))
    # x<s1 の節点は B の周期延長（x+1 を使わず x−s2 が負になるだけ：多項式の延長として同じ関数）→ 周期でないので、B は x+1 で評価
    xb=np.where(xs<s1-1e-15,xs+1.0,xs)
    u=np.where(inA,fa(xs),fb(xb)); z1=h*np.where(inA,dfa(xs,1),dfb(xb,1)); z2=h*h*np.where(inA,dfa(xs,2),dfb(xb,2))
    # 跳び：界面 1（左 B・右 A）：q=P_A−P_B（B は s1+1 まわり…x に s1 を入れて B は x+1）
    def jumps(pr,pl,spos,prx,plx):    # q^(m)(s)=pr^(m)−pl^(m)
        return np.array([ (prx(spos,m)-plx(spos,m)) for m in range(6)])
    J1=jumps(None,None,s1,lambda x,m:dfa(x,m),lambda x,m:dfb(x+1.0,m))
    J2=jumps(None,None,s2,lambda x,m:dfb(x,m),lambda x,m:dfa(x,m))
    C1=np.zeros(N); C2=np.zeros(N)
    for (kk,th,J,sgn) in ((k1,th1,J1,1),(k2,th2,J2,1)):
        Jh=np.array([J[m]*h**m for m in range(6)])
        js,R1,R2=C_direct_window(N,kk,th,Jh)
        for i,j in enumerate(js):
            if 1<=i<=6: C1[j%N]+=R1[i]; C2[j%N]+=R2[i]
    # 組み立て
    A=np.zeros((2*N,2*N));B=np.zeros((2*N,N))
    for j in range(N):
        jm,jp=(j-1)%N,(j+1)%N
        A[2*j,2*j]+=1;A[2*j,2*jm]+=7/16;A[2*j,2*jp]+=7/16;A[2*j,2*jm+1]+=1/16;A[2*j,2*jp+1]-=1/16;B[2*j,jp]-=15/16;B[2*j,jm]+=15/16
        A[2*j+1,2*j+1]+=1;A[2*j+1,2*jm+1]-=1/8;A[2*j+1,2*jp+1]-=1/8;A[2*j+1,2*jm]-=9/8;A[2*j+1,2*jp]+=9/8;B[2*j+1,jm]-=3;B[2*j+1,jp]-=3;B[2*j+1,j]+=6
    rhs=-np.dot(B,u)
    # 行は A z + B u = 0（ライブラリ）。厳密な値に当てた残差 A z_ex + B u = C_Γ → A z = −B u + C_Γ
    C=np.zeros(2*N); C[0::2]=C1; C[1::2]=C2
    zex=np.zeros(2*N); zex[0::2]=z1; zex[1::2]=z2
    res=np.dot(A,zex)-rhs
    z0=np.linalg.solve(A,rhs); zc=np.linalg.solve(A,rhs+(C if corr else 0))
    return np.abs(res-C).max(),np.abs(zc-zex).max(),np.abs(z0-zex).max(),np.abs(u).max()
print("通し検査：（残差と C_Γ の差）・（補正あり z の誤差）・（補正なし z の誤差）・|u|最大")
for th in (0.0,0.3,0.7,1-1e-9,0.5):
    for k2 in (22,):
        r=solve(th,0.4); print("  θ1=%g θ2=0.4：%.2e %.2e %.2e (|u|max %.1f)"%(th,*r[:3],r[3]))
