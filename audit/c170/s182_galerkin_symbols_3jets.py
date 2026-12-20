# 順 2（P0-a の確かめ）：同じガレルキン（五次エルミート C²・試験＝試行）に 3 つの jet を入れた記号。mpmath 60 桁。
# jet：(CCD) ライブラリの内部の 2 行（1 階 z¹=hu′・2 階 z²=h²u″ を 1 つの陰な連立で）／(Padé) 通常のコンパクト差分（1 階 f′_{i+1}+4f′_i+f′_{i−1}=3(f_{i+1}−f_{i−1})/h・2 階 f″_{i+1}+10f″_i+f″_{i−1}=12(f_{i+1}−2f_i+f_{i−1})/h²：別々の連立・どちらも 4 次）／(陽) 6 次の陽な中心差分（1 階：(45(f₁−f₋₁)−9(f₂−f₋₂)+(f₃−f₋₃))/60・2 階：(−490f₀+270(f₁+f₋₁)−27(f₂+f₋₂)+2(f₃+f₋₃))/180）。
# 記号：u_j=e^{iκj}・z=ζ(κ)u・要素のデータ d=(1,ζ1,ζ2,e^{iκ},ζ1e^{iκ},ζ2e^{iκ})・λ=d^H G₁ d/(d^H G d)（G=∫ΦΦᵀ・G₁=∫ΦΦ′ᵀ）。
import mpmath as mp
mp.mp.dps=120
def hermite_coef_matrix():
    # Φ_k(t) の係数（t∈[0,1]・データ (u0,z1_0,z2_0,u1,z1_1,z2_1)）
    rows=[]
    for k in range(6):
        e=[mp.mpf(1) if i==k else mp.mpf(0) for i in range(6)]
        u0,d0,e0,u1,d1,e1=e; c0,c1,c2=u0,d0,e0/2
        A=mp.matrix([[1,1,1],[3,4,5],[6,12,20]]); b=mp.matrix([u1-(c0+c1+c2),d1-(c1+2*c2),e1-2*c2]); c345=mp.lu_solve(A,b)
        rows.append([c0,c1,c2,c345[0],c345[1],c345[2]])
    return rows
Cf=hermite_coef_matrix()
def gram():
    G=mp.zeros(6,6); G1=mp.zeros(6,6)
    for i in range(6):
        for j in range(6):
            s=mp.mpf(0); s1=mp.mpf(0)
            for p in range(6):
                for q in range(6):
                    s+=Cf[i][p]*Cf[j][q]/(p+q+1)
                    if q>=1: s1+=Cf[i][p]*Cf[j][q]*q/(p+q)
            G[i,j]=s; G1[i,j]=s1
    return G,G1
G,G1=gram()
def zeta(kind,k):
    I=mp.mpc(0,1); e=mp.e**(I*k); em=1/e
    if kind=='CCD':
        # r1: z1(1+7/16(e+em))+z2(1/16)(em−e)+(−15/16)(e−em)=0・r2: z2(1−1/4 cos... ) 
        a11=1+mp.mpf(7)/16*(e+em); a12=(em-e)/16; b1=mp.mpf(15)/16*(e-em)
        a21=mp.mpf(9)/8*(e-em); a22=1-(e+em)/8; b2=3*(e-2+em)
        det=a11*a22-a12*a21; z1=(b1*a22-a12*b2)/det; z2=(a11*b2-a21*b1)/det; return z1,z2
    if kind=='Pade':
        z1=3*(e-em)/(4+e+em); z2=12*(e-2+em)/(10+e+em); return z1,z2
    if kind=='Exp6':
        e2=e*e; e3=e2*e; z1=(45*(e-em)-9*(e2-1/e2)+(e3-1/e3))/60; z2=(-490+270*(e+em)-27*(e2+1/e2)+2*(e3+1/e3))/180; return z1,z2
def lam(kind,k):
    I=mp.mpc(0,1); e=mp.e**(I*k); z1,z2=zeta(kind,k); d=mp.matrix([1,z1,z2,e,z1*e,z2*e])
    num=(d.H*(G1*d))[0]; den=(d.H*(G*d))[0]; return num/den
if __name__=='__main__':
    print("既知：G の対称性・∫Φ=（u0,u1 の行の和＝1）：", mp.nstr(max(abs(G[i,j]-G[j,i]) for i in range(6) for j in range(6)),3))
    for kind in ('CCD','Pade','Exp6'):
        l=lam(kind,mp.mpf('1e-3')); print(kind,"小さい κ の確認：Im λ/κ−1 =",mp.nstr(l.imag/mp.mpf('1e-3')-1,6),"・Re λ=",mp.nstr(l.real,3))
    print("κ=π/2：絶対誤差 Im λ−κ・相対（κ で割る）")
    for kind in ('CCD','Pade','Exp6'):
        # 比較：jet 自身（ガレルキンなし）の z1 の虚部
        k=mp.pi/2; l=lam(kind,k); z1,_=zeta(kind,k)
        print("  %s：ガレルキン Im λ−κ=%s（相対 %s）｜jet の微分そのもの Im ζ1−κ=%s（相対 %s）"%(kind,mp.nstr(l.imag-k,4),mp.nstr((l.imag-k)/k,4),mp.nstr(z1.imag-k,4),mp.nstr((z1.imag-k)/k,4)))
    print("先頭の項（Im λ の Taylor：κ^p の係数）：mp.taylor で κ=0 の周り（偶奇：Im λ は奇関数）")
    for kind in ('CCD','Pade','Exp6'):
        f=lambda x:mp.im(lam(kind,x)); co=mp.taylor(f,0,17)
        lead=[(p,co[p]) for p in range(2,18) if abs(co[p]-(1 if p==1 else 0))>mp.mpf('1e-40')][:2]
        print("  %s：ガレルキンの Im λ の Taylor：先頭の誤差項 %s"%(kind,"  ".join("κ^%d の係数 %s"%(p,mp.nstr(c,8)) for p,c in lead)))
        g=lambda x:mp.im(zeta(kind,x)[0]); cj=mp.taylor(g,0,17)
        leadj=[(p,cj[p]) for p in range(2,18) if abs(cj[p])>mp.mpf('1e-40')][:1]
        print("      jet の 1 階 Im ζ1 の先頭の誤差項：%s"%"  ".join("κ^%d の係数 %s"%(p,mp.nstr(c,8)) for p,c in leadj))
