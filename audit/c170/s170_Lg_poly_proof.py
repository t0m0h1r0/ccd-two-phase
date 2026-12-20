# 順 2：Lg(α)∈[5/12,7/12] の証明（計算機つき）。方式：ライブラリの CCD ＋ 五次エルミート。
# (i) g=(x−s)_+ は各側で 1 次式 ⇒ 厳密な片側 jets からの CCD の誤差 e=z−z_ex は A e=−C_Γ(α)（段 1 の恒等式）・C_Γ(α) は α の 1 次式（q(x_j)=(x_j−s)=(j−k−α)h）
#     ⇒ e の節点 k,k+1 の 4 成分は α の 1 次式 ⇒ エルミート五次の微分（t=αh での基底の微分：α の 4 次）× jets（α の 1 次）⇒ Lg は α の 5 次多項式（exactly）。
# (ii) 反射（x→2s−x）で Lg(α)+Lg(1−α)=1・Lg(0)=Lg(1)=1/2（a=0：節点が s に一致）。
# (iii) 5 次多項式の係数を高精度（mpmath）で求め、導関数の実根と端点で最大・最小を評価。
import mpmath as mp, numpy as np
mp.mp.dps=40
def lg_poly(M=50):
    """無限の直線を窓 −M..M で解く（g の厳密な jets を窓の外に置く・Green 関数の減衰 0.455^M≈1e-17）。α の値 6 点で Lg を計算し 5 次多項式に内挿（(i) より厳密）。"""
    def Lg(alpha):
        n=2*M+1; js=list(range(-M,M+1)); s=alpha   # h=1・節点 0 と 1 の間に s=α
        g=[max(j-s,0) for j in js]; z1x=[1 if j>=s else 0 for j in js]; z2x=[0]*n
        nin=n-2; A=mp.zeros(2*nin,2*nin); b=mp.zeros(2*nin,1)
        for jj in range(1,n-1):
            r=2*(jj-1)
            for w in (0,1):
                rr=r+w
                for p,j in enumerate((jj-1,jj,jj+1)):
                    cu=(15/mp.mpf(16),0,-15/mp.mpf(16))[p] if w==0 else (-3,6,-3)[p]
                    a1=(mp.mpf(7)/16,1,mp.mpf(7)/16)[p] if w==0 else (-mp.mpf(9)/8,0,mp.mpf(9)/8)[p]
                    a2=(mp.mpf(1)/16,0,-mp.mpf(1)/16)[p] if w==0 else (-mp.mpf(1)/8,1,-mp.mpf(1)/8)[p]
                    # 行 r1: z1_i+7/16(z1±)+1/16(z2_{i−1}−z2_{i+1})−15/16(u_{i+1}−u_{i−1}) ⇒ u の係数：u_{i+1}:−15/16・u_{i−1}:+15/16
                    cu=(mp.mpf(15)/16,0,-mp.mpf(15)/16)[p] if w==0 else (-3,6,-3)[p]
                    b[rr]-=cu*g[j]
                    if 1<=j<=n-2: A[rr,2*(j-1)]+=a1; A[rr,2*(j-1)+1]+=a2
                    else: b[rr]-=a1*z1x[j]+a2*z2x[j]
        z=mp.lu_solve(A,b)
        i0=M; i1=M+1
        u0,u1=g[i0],g[i1]; d0=z[2*(i0-1)]; e0=z[2*(i0-1)+1]; d1=z[2*(i1-1)]; e1=z[2*(i1-1)+1]
        L=mp.mpf(1); c0,c1,c2=u0,d0,e0/2
        Am=mp.matrix([[L**3,L**4,L**5],[3*L**2,4*L**3,5*L**4],[6*L,12*L**2,20*L**3]]); bb=mp.matrix([u1-(c0+c1*L+c2*L**2),d1-(c1+2*c2*L),e1-2*c2])
        c3,c4,c5=mp.lu_solve(Am,bb); t=alpha
        return c1+2*c2*t+3*c3*t**2+4*c4*t**3+5*c5*t**4
    return Lg
Lg=lg_poly()
al=[mp.mpf(i)/5 for i in range(6)]; al=[mp.mpf(x) for x in ("0.05","0.2","0.4","0.6","0.8","0.95")]
y=[Lg(a) for a in al]
V=mp.matrix([[a**k for k in range(6)] for a in al]); c=mp.lu_solve(V,mp.matrix(y))
print("係数 c0..c5 =",[mp.nstr(x,16) for x in c])
p=lambda x:sum(c[k]*x**k for k in range(6))
# 検算：別の α で直接計算した値との差・対称性・端点
for a in ("0.13","0.5","0.77"):
    a=mp.mpf(a); print("  α=%s：直接 %s 多項式 %s 差 %s"%(mp.nstr(a,3),mp.nstr(Lg(a),12),mp.nstr(p(a),12),mp.nstr(abs(Lg(a)-p(a)),3)))
print("  p(0)+p(1)=%s・p(0.3)+p(0.7)=%s"%(mp.nstr(p(0)+p(1),12),mp.nstr(p(mp.mpf('0.3'))+p(mp.mpf('0.7')),12)))
dc=[k*c[k] for k in range(1,6)]
roots=mp.polyroots(dc[::-1],maxsteps=200,extraprec=100)
cand=[mp.re(r) for r in roots if abs(mp.im(r))<1e-20 and 0<=mp.re(r)<=1]+[mp.mpf(0),mp.mpf(1)]
vals=[(mp.nstr(r,10),mp.nstr(p(r),12)) for r in cand]
print("停留点・端点の (α,p)：",vals)
mx=max(p(r) for r in cand); mn=min(p(r) for r in cand)
print("max=%s（7/12=%s・余裕 %s）min=%s（5/12=%s・余裕 %s）"%(mp.nstr(mx,12),mp.nstr(mp.mpf(7)/12,12),mp.nstr(mp.mpf(7)/12-mx,6),mp.nstr(mn,12),mp.nstr(mp.mpf(5)/12,12),mp.nstr(mn-mp.mpf(5)/12,6)))
