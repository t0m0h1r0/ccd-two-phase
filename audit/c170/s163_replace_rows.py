# 順 3 前段：案 A（最も近い格子の点を界面の点に置き換える）の CCD の行の族を 1 つ定義し、静的な量を測る。
# 方式：配置の形（ライブラリの CCD の内部 2 行・係数そのまま＋置き換えた点とその両隣の行の族）。CCD の結果ではなく行の族の性質。
# 定義（T1・s162 と同じ尺度）：点 j の行は 3 点 (j-1,j,j+1) の (u, z1=h u', z2=h² u'')（h＝一様な間隔）の 9 個の係数 [a-,a0,a+, b-,b0,b+, c-,c0,c+]。
#   条件：1,x,…,x^q（x は点 j を原点）に厳密（q=5：案 A の定義・q=4：T1 の挿入の定義）＋正規化（階 1 の行は b0=1・階 2 の行は c0=1）。
#   族の元：この線形の条件を満たす最小ノルム（numpy の lstsq）。族の次元は 9−(q+2)。
import numpy as np, sys
sys.path.insert(0,'.')
from s162_jump_def import fam
LIB1=([15/16,0,-15/16],[7/16,1,7/16],[1/16,0,-1/16])   # 階 1：(u, z1, z2) の係数
LIB2=([-3,6,-3],[-9/8,0,9/8],[-1/8,1,-1/8])
def build(N,d,q=5,kcell=None):
    """格子 x_i=ih（i=0..N-1）の点 i* を位置 i*h+d（|d|≤h/2）に置き換える。点の数 N。"""
    h=1/N; ist=N//4; xs=np.arange(N)*h; xs[ist]+=d*h
    M=N; special={(ist-1)%M,ist,(ist+1)%M}
    A=np.zeros((2*M,2*M)); B=np.zeros((2*M,M))
    for j in range(M):
        js=((j-1)%M,j,(j+1)%M)
        for which in (1,2):
            r=2*j+which-1
            if j in special:
                xm,x0,xp=xs[js[0]],xs[j],xs[js[2]]
                if j==0: xm-=1.0
                if j==M-1: xp+=1.0
                c=fam(xm,x0,xp,which,h,q)
                for p,jj in enumerate(js): B[r,jj]+=c[p]; A[r,2*jj]+=c[3+p]; A[r,2*jj+1]+=c[6+p]
            else:
                cu,cz1,cz2=LIB1 if which==1 else LIB2
                for p,jj in enumerate(js):
                    B[r,jj]+=-cu[p]*0+ (cu[p] if which==2 else cu[p]); A[r,2*jj]+=cz1[p]; A[r,2*jj+1]+=cz2[p]
    return A,B,xs
if __name__=='__main__':
    N=16; h=1/N
    # 既知の答え：d=0（置き換えが元の位置）→ 全ての行がライブラリの行と同じ（q=5 の最小ノルムの元が、ライブラリの行に一致するか）
    A0,B0,xs=build(N,0.0,5)
    f=lambda x:np.sin(2*np.pi*x); df=lambda x:2*np.pi*np.cos(2*np.pi*x)
    Z=-np.linalg.solve(A0,B0); z=np.dot(Z,f(xs))
    print("既知の答え d=0：z¹ の誤差 %.2e（ライブラリ内部の行のみの値 %.2e）"%(np.abs(z[0::2]-h*df(xs)).max(),0))
    print("案 A の行の族（q=5）：置き換えの位置 d/h∈[−0.5,0.5]・間隔の比 → σ_min(A)・‖Z‖max・z¹ の誤差・F の場 u=1+½sin2πx+¼cos4πx")
    g=lambda x:1+0.5*np.sin(2*np.pi*x)+0.25*np.cos(4*np.pi*x); dg=lambda x:np.pi*np.cos(2*np.pi*x)-np.pi*np.sin(4*np.pi*x)
    for q in (5,4):
        print(" q=%d："%q)
        for d in (0.0,0.1,0.25,0.4,0.49,0.4999,-0.4999):
            A,B,xs=build(N,d,q); s=np.linalg.svd(A,compute_uv=False); Z=-np.linalg.solve(A,B)
            z=np.dot(Z,g(xs)); dx=np.diff(np.append(xs,xs[0]+1)); 
            print("  d/h=%+.4f：Δx 比=%.2f σ_min(A)=%.3e ‖Z‖max=%.2f z¹ 誤差=%.2e"%(d,dx.max()/dx.min(),s[-1],np.abs(Z).max(),np.abs(z[0::2]-h*dg(xs)).max()))
    print("次数（d/h=0.4999・q=5 と q=4）：z¹ の誤差 N=16・32・64 と傾き；切り替え（d=+½ の i* と d=−½ の i*+1）の Z の枠ごとの飛び")
    for q in (5,4):
        e=[]
        for n in (16,32,64):
            A,B,xs=build(n,0.4999,q); Z=-np.linalg.solve(A,B); z=np.dot(Z,g(xs)); e.append(np.abs(z[0::2]-(1/n)*dg(xs)).max())
        print(" q=%d：%s 傾き %.2f・%.2f"%(q," ".join("%.2e"%v for v in e),np.log2(e[0]/e[1]),np.log2(e[1]/e[2])))
    for q in (5,4):
        n=16; A,B,xs=build(n,0.4999,q); Zb=-np.linalg.solve(A,B)
        # 切り替え後：点 i*+1 が置き換え（位置 −0.4999 ）：枠は位置の順なので i*+1 を置き換える構成を別に作る
        import types
        h=1/n
        def build2(d,ist):
            xs=np.arange(n)*h; xs[ist]+=d*h; M=n; special={(ist-1)%M,ist,(ist+1)%M}
            A=np.zeros((2*M,2*M)); B=np.zeros((2*M,M))
            for j in range(M):
                js=((j-1)%M,j,(j+1)%M)
                for which in (1,2):
                    r=2*j+which-1
                    if j in special:
                        c=fam(xs[js[0]]-(1.0 if j==0 else 0),xs[j],xs[js[2]]+(1.0 if j==M-1 else 0),which,h,q)
                        for p,jj in enumerate(js): B[r,jj]+=c[p]; A[r,2*jj]+=c[3+p]; A[r,2*jj+1]+=c[6+p]
                    else:
                        cu,cz1,cz2=LIB1 if which==1 else LIB2
                        for p,jj in enumerate(js): B[r,jj]+=cu[p]; A[r,2*jj]+=cz1[p]; A[r,2*jj+1]+=cz2[p]
            return A,B,xs
        A2,B2,xs2=build2(-0.4999,n//4+1); Za=-np.linalg.solve(A2,B2)
        za=np.dot(Za,g(xs2)); zb=np.dot(Zb,g(xs))
        print(" q=%d：|Z₋−Z₊|最大=%.2f・滑らかな場の z¹ の飛び=%.2e（点の位置の差は %.1e h）"%(q,np.abs(Zb-Za).max(),np.abs(za[0::2]-zb[0::2]).max(),0.0))
