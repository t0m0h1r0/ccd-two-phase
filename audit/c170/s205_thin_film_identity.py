# (2) 薄膜の恒等式の厳密な検算：B₂=w²(t²−t)/2・B₃=w³(t³−t)/6（膜内・外は 0）が T の組み合わせで書け、(I−J_h)B_k=B_k（J_hB_k=0：膜内に節点なし）⇒ χ̂ の同じ組み合わせに等しい。有理数で全セル・全区間。
import sys, io, contextlib
from fractions import Fraction as F
sys.path.insert(0,'.')
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
N=E.N
def Bk_pieces(kind,s1,w,c):
    s2=s1+w
    """セル c の B_kind の区分（同じ cuts：s₁,s₂ で割る）"""
    cuts=[F(0),F(1)]
    for s in (s1,s2):
        rel=s-c
        if 0<rel<1: cuts.append(rel)
    cuts=sorted(set(cuts)); out=[]
    for a,b in zip(cuts[:-1],cuts[1:]):
        mid=(a+b)/2; x=c+mid
        if s1<=x<=s2:
            # t=(x−s₁)/w を x のべき（セル座標 τ=x−c）で： (x−s₁)=τ−rel1
            r1=s1-c
            if kind==2: poly=[ (r1*r1)/2*0 ]  # 後で
            # B₂=(x−s₁)²/2−(w/2)(x−s₁)・B₃=(x−s₁)³/6−(w²/6)(x−s₁)
            u=[-r1,F(1)]    # (τ−r1)
            if kind==2: poly=E.padd(E.pscale(E.pmul(u,u),F(1,2)),E.pscale(u,-w/2))
            else: poly=E.padd(E.pscale(E.pmul(E.pmul(u,u),u),F(1,6)),E.pscale(u,-w*w/6))
        else: poly=[F(0)]
        out.append((a,b,poly))
    return out,cuts
def eval_pieces(pcs,t):
    for (a,b,p) in pcs:
        if a<=t<=b: return sum(c*t**q for q,c in enumerate(p))
def combo(kind,s1,w,c,t):
    s2=s1+w
    f=lambda k,s: sum(coef*t**q for q,coef in enumerate([pp for (a,b,pp) in E.chi_cell_pieces(k,s,c) if a<=t<=b][0]))
    if kind==2: return f(2,s1)-(w/2)*f(1,s1)-f(2,s2)-(w/2)*f(1,s2)
    return f(3,s1)-(w*w/6)*f(1,s1)-f(3,s2)-w*f(2,s2)-(w*w/3)*f(1,s2)
for w in (F(1,2),F(1,8),F(1,64)):
    s1=F(12)+F(1,4)
    for kind in (2,3):
        mx=F(0)
        for c in range(8,18):
            pcs,cuts=Bk_pieces(kind,s1,w,c)
            for t in [F(i,16)+F(1,32) for i in range(16)]+[F(k,3) for k in (1,2)]:
                mx=max(mx,abs(eval_pieces(pcs,t)-combo(kind,s1,w,c,t)))
        # ∫B²
        tot=F(0)
        for c in range(12,13):
            pcs,cuts=Bk_pieces(kind,s1,w,c)
            for (a,b,p) in pcs: tot+=E.integrate(E.pmul(p,p),a,b)
        ref=w**5/120 if kind==2 else 2*w**7/945
        print("w=%s・B_%d：全セル・全点で (B_k)−(χ̂ の組み合わせ) の最大 = %s（0 なら厳密）・∫B²=%s（式 %s）：一致 %s"%(w,kind,mx,tot,ref,tot==ref))
