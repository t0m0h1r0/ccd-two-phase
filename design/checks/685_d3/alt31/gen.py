from fractions import Fraction as F; from math import comb,factorial
def pieces(al):          # tie_box の並び：a=0..5、[2-a,3-a] の上、局所の x
    out=[]
    for a in range(6):
        x0=2-a; p=[F(0)]*6
        for k in range(7):                      # B5 = 1/120 Σ(-1)^k C(6,k)(x+3-k)_+^5
            s=x0+3-k
            if s>=0:
                for i in range(6): p[i]+=F((-1)**k*comb(6,k)*comb(5,i)*s**(5-i),120)
        d2=[(i+2)*(i+1)*p[i+2] for i in range(4)]+[F(0)]*2
        out.append([p[i]-al*d2[i] for i in range(6)])
    return out
def ker(al):             # c0+2Σc_k cos kξ = 1/b(ξ) + O(ξ^8)、b=(s/ξ²)³(1+αξ²)
    P=pieces(al); m=[sum(c*F(comb(n,i))*F(2-a)**(n-i)/(i+j+1) for a,p in enumerate(P) for i in range(n+1) for j,c in enumerate(p)) for n in (0,2,4,6)]
    nd=[P[2][0],P[1][0],P[0][0]]; b=[nd[0]+2*nd[1]+2*nd[2]]+[2*F((-1)**n,factorial(2*n))*(nd[1]+nd[2]*2**(2*n)) for n in (1,2,3)]; g=[F(1)]
    for n in range(1,4): g.append(-sum(b[k]*g[n-k] for k in range(1,n+1)))
    # Σ: c0+2(c1+c2+c3)=g0 ; 2Σ c_k k^{2n}(-1)^n/(2n)! = g_n
    A=[[F(1),F(2),F(2),F(2)]]+[[F(0)]+[F(2*(-1)**n*k**(2*n),factorial(2*n)) for k in (1,2,3)] for n in (1,2,3)]; y=g[:]
    for i in range(4):
        q=A[i][i]; A[i]=[v/q for v in A[i]]; y[i]/=q
        for r in range(4):
            if r!=i: f=A[r][i]; A[r]=[u-f*v for u,v in zip(A[r],A[i])]; y[r]-=f*y[i]
    return y
if __name__=="__main__":
    PIECE=[[F(1,90),F(-1,20),F(11,120),F(-31,360),F(1,24),F(-1,120)],[F(2,9),F(-2,5),F(2,15),F(13,72),F(-1,6),F(1,24)],[F(8,15),F(0),F(-9,20),F(-1,36),F(1,4),F(-1,12)],[F(2,9),F(2,5),F(2,15),F(-5,36),F(-1,6),F(1,12)],[F(1,90),F(1,20),F(11,120),F(5,72),F(1,24),F(-1,24)],[F(0),F(0),F(0),F(1,360),F(0),F(1,120)]]
    KER=[F(1454,675),F(-158,225),F(311,2250),F(-44,3375)]
    print("E piece",pieces(F(-1,60))==PIECE,"ker",ker(F(-1,60))==KER); print("α=0 ker",ker(F(0)),"節点",[pieces(F(0))[a][0] for a in (2,1,0)])
