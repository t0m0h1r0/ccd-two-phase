# 通過の前後の z の飛びの定義の確認（E 7790916204 (d)(e) との突き合わせ）。
# 方式：配置の形（ライブラリの CCD の内部の 2 行＋挿入点とその両隣の行の族 q=4）。CCD の結果ではなく、行の族の性質。
import numpy as np, sys
sys.path.insert(0,'.')
def fam(xm,x0,xp,which,h,q):
    xs=np.array([xm,x0,xp]); Mx=[]
    for k in range(q+1):
        row=[(xs[p]-x0)**k for p in range(3)]
        row+=[h*(k*(xs[p]-x0)**(k-1) if k>=1 else 0.0) for p in range(3)]
        row+=[h*h*(k*(k-1)*(xs[p]-x0)**(k-2) if k>=2 else 0.0) for p in range(3)]
        Mx.append(row)
    norm=np.zeros(9); norm[4 if which==1 else 7]=1
    Aeq=np.vstack([np.array(Mx),norm]); beq=np.zeros(q+2); beq[-1]=1
    return np.linalg.lstsq(Aeq,beq,rcond=None)[0]
def Zq(N,theta,kcell,q=4,wide=True):
    h=1/N; xs=list(np.arange(N)*h); xs.insert(kcell+1,kcell*h+theta*h); xs=np.array(xs); M=len(xs)
    ins=kcell+1; special={(ins-1)%M,ins,(ins+1)%M}
    A=np.zeros((2*M,2*M)); B=np.zeros((2*M,M))
    for j in range(M):
        for which in (1,2):
            r=2*j+which-1; js=((j-1)%M,j,(j+1)%M)
            if j in special:
                xm,x0,xp=xs[js[0]],xs[j],xs[js[2]]
                if j==0: xm-=1.0
                if j==M-1: xp+=1.0
                c=fam(xm,x0,xp,which,h,q)
                for p,jj in enumerate(js): B[r,jj]+=c[p]; A[r,2*jj]+=c[3+p]; A[r,2*jj+1]+=c[6+p]
            else:
                if which==1: cu=[15/16,0,-15/16]; cz1=[1/16*0+7/16,1,7/16]; cz2=[1/16,0,-1/16]
                else: cu=[-3,6,-3]; cz1=[-9/8,0,9/8]; cz2=[-1/8,1,-1/8]
                # r1: z1_i+7/16(z1±)+1/16(z2_{i-1}-z2_{i+1})-15/16(u_{i+1}-u_{i-1}); r2: z2_i-1/8 z2±+9/8(z1_{i+1}-z1_{i-1})-3(u_{i+1}-2u_i+u_{i-1})
                for p,jj in enumerate(js):
                    B[r,jj]+=cu[p] if which==2 else (15/16,0,-15/16)[p]
                    A[r,2*jj]+=cz1[p] if which==2 else (7/16,1,7/16)[p]
                    A[r,2*jj+1]+=cz2[p] if which==1 else (-1/8,1,-1/8)[p]
                if which==1: pass
    return -np.linalg.solve(A,B),xs
f=lambda x:1+0.5*np.sin(2*np.pi*x)+0.25*np.cos(4*np.pi*x)
df=lambda x:np.pi*np.cos(2*np.pi*x)-np.pi*np.sin(4*np.pi*x)
if __name__=='__main__':
    N=16;k=N//4;h=1/N
    # 既知の答え：θ=0.5 の挿入点 → z¹ の誤差が小さい
    Z,xs=Zq(N,0.5,k); print("既知：θ=0.5 の z¹ の誤差 %.2e"%np.abs((np.dot(Z,f(xs))[0::2])-h*df(xs)).max())
    print("q=4・N=16・E の場：(d1)|Z₋−Z₊|最大／(d2)|z¹₋−z¹₊|／z¹ の誤差")
    for eps in (1e-1,1e-2,1e-3,1e-4,1e-6):
        Zb,xb=Zq(N,1-eps,k); Za,xa=Zq(N,eps,k+1)
        zb=np.dot(Zb,f(xb)); za=np.dot(Za,f(xa))
        print(" ε=%g：%.2f｜%.2e｜前%.2e 後%.2e"%(eps,np.abs(Zb-Za).max(),np.abs(zb[0::2]-za[0::2]).max(),np.abs(zb[0::2]-h*df(xb)).max(),np.abs(za[0::2]-h*df(xa)).max()))
    print("(e) max Re eig(−Z₁)（Z₁=z¹ の行、×h なし＝h を単位）：")
    for th in (0.5,0.1,0.01,1e-3,1e-4,1e-6):
        Z,xs=Zq(N,th,k); ev=np.linalg.eigvals(-Z[0::2]); print(" θ=%g：max Re=%+.3e  ρ=%.3f"%(th,ev.real.max(),np.abs(ev).max()))
