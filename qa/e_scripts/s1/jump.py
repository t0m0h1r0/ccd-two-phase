import numpy as np
from math import factorial
# library rows (docstring), unknowns per node (z1=h u', z2=h^2 u''):
# r1: z1_i + 7/16 (z1_{i-1}+z1_{i+1}) + 1/16 (z2_{i-1}-z2_{i+1}) - 15/16 (u_{i+1}-u_{i-1}) = 0
# r2: z2_i - 1/8 (z2_{i-1}+z2_{i+1}) + 9/8 (z1_{i+1}-z1_{i-1}) - 3 (u_{i+1}-2u_i+u_{i-1}) = 0
def rowcoef():
    # coefficients on neighbours l=-1,0,+1 for (u, z1, z2), per row
    r1={-1:(15/16,7/16,1/16), 0:(0,1,0), 1:(-15/16,7/16,-1/16)}
    r2={-1:(-3,-9/8,-1/8), 0:(6,0,1), 1:(-3,9/8,-1/8)}
    return r1,r2
R1,R2=rowcoef()
def residual(row,data):  # data[l]=(u,z1,z2) at l=-1,0,1
    return sum(sum(c*d for c,d in zip(row[l],data[l])) for l in (-1,0,1))
def assemble(N):
    A=np.zeros((2*N,2*N)); B=np.zeros((2*N,N))
    for i in range(N):
        for l in (-1,0,1):
            j=(i+l)%N
            B[2*i,j]+=R1[l][0]; A[2*i,2*j]+=R1[l][1]; A[2*i,2*j+1]+=R1[l][2]
            B[2*i+1,j]+=R2[l][0]; A[2*i+1,2*j]+=R2[l][1]; A[2*i+1,2*j+1]+=R2[l][2]
    return A,B
def derivs(coef,x):  # polynomial sum coef[k] x^k : value, first, second derivative
    p=np.polynomial.polynomial
    return p.polyval(x,coef), p.polyval(x,p.polyder(coef,1)), p.polyval(x,p.polyder(coef,2))
def test_global(N=32,seed=0,s1=0.2371,s2=0.6013,deg=5):
    rng=np.random.default_rng(seed); h=1.0/N
    segs=[rng.standard_normal(deg+1)*0.5 for _ in range(2)]   # segment A on [s1,s2), B on [s2,s1+1)
    def seg_of(x):  # x in [0,1) -> 0 if s1<=x<s2 else 1 ; polynomials in unwrapped coordinate
        return 0 if (s1<=x<s2) else 1
    # polynomials in local coordinate y=x (A) and y=x (B for x>=s2) or x+1 for x<s1
    def val(j):
        x=j*h; sg=seg_of(x); y=x+1.0 if (sg==1 and x<s1) else x
        u,d1,d2=derivs(segs[sg],y); return u,h*d1,h*h*d2
    data=[val(j) for j in range(N)]
    u=np.array([d[0] for d in data]); zex=np.array([[d[1],d[2]] for d in data]).ravel()
    # jump polynomial at s1 (left=B(x+1 form) , right=A) and s2 (left=A, right=B)
    def jump_poly(left,right,shift_left,shift_right,s):
        # D(x)=p_right(x+shift_right) - p_left(x+shift_left) as polynomial in (x-s)
        pr=np.polynomial.polynomial; # build via Taylor expansion at s
        T=np.zeros(deg+1)
        for k in range(deg+1):
            dk_r=pr.polyval(s+shift_right,pr.polyder(right,k)) if k>0 else pr.polyval(s+shift_right,right)
            dk_l=pr.polyval(s+shift_left,pr.polyder(left,k)) if k>0 else pr.polyval(s+shift_left,left)
            T[k]=(dk_r-dk_l)/factorial(k)      # coefficients of (x-s)^k : Taylor of the difference
        return T
    D1=jump_poly(segs[1],segs[0],1.0,0.0,s1)   # at s1 : left=B (y=x+1), right=A
    D2=jump_poly(segs[0],segs[1],0.0,0.0,s2)   # at s2 : left=A, right=B
    ifaces=[(s1,D1),(s2,D2)]
    # C from jumps only
    C=np.zeros(2*N)
    for i in range(N):
        xi=i*h
        for (s,Dp) in ifaces:
            side_i = xi>=s            # right side of this interface? (x_j>=s: right) ; periodic handled by unwrapped neighbour positions
            for l in (-1,0,1):
                if l==0: continue
                xl=(i+l)*h
                # use unwrapped coordinates relative to this interface: choose representative of s nearest to xi
                for sh in (-1.0,0.0,1.0):
                    ss=s+sh
                    if abs(xi-ss)<=2*h and ((xi>=ss) != (xl>=ss)):
                        dx=xl-ss
                        Dv=np.polynomial.polynomial.polyval(dx,Dp); D1v=np.polynomial.polynomial.polyval(dx,np.polynomial.polynomial.polyder(Dp,1))*h; D2v=np.polynomial.polynomial.polyval(dx,np.polynomial.polynomial.polyder(Dp,2))*h*h
                        sign=1.0 if (xi<ss) else -1.0    # i left, l right: actual=ext+D ; i right, l left: actual=ext-D
                        C[2*i]+=sign*(R1[l][0]*Dv+R1[l][1]*D1v+R1[l][2]*D2v)
                        C[2*i+1]+=sign*(R2[l][0]*Dv+R2[l][1]*D1v+R2[l][2]*D2v)
    A,B=assemble(N)
    zsol=np.linalg.solve(A,-B @ u+C)
    # direct residual of exact one-sided data (should equal C)
    Rdir=A @ zex+B @ u
    return np.abs(zsol-zex).max(), np.abs(Rdir-C).max(), np.abs(zex).max(), int((np.abs(C)>1e-13).sum())
if __name__=="__main__":
    for deg in (0,1,2,3,4,5):
        print("deg",deg,"max|z-zex|=%.1e  |Rdir-C|=%.1e  max|z|=%.2f  nonzero C entries=%d"%test_global(deg=deg))
    for (a,b) in ((0.2371,0.6013),(0.25,0.6),(0.25+1e-9,0.5+1.0/32*0.5)):
        print("iface positions",a,b,"deg5: max|z-zex|=%.1e |Rdir-C|=%.1e"%test_global(s1=a,s2=b)[:2])
