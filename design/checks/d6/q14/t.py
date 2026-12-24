import sympy as sp
T=sp.symbols('T'); X0,t0=sp.symbols('x t')
c={(i,j):sp.Symbol(f'u{i}{j}') for i in range(4) for j in range(4) if i+j<=3}  # t^i x^j, at (t_n,x)
def D(a,b,p=0,q=0):  # derivative d_t^p d_x^q u at offset (a,b)
    return sum(c[i,j]*a**(i-p)*b**(j-q)/sp.factorial(i-p)/sp.factorial(j-q) for (i,j) in c if i>=p and j>=q)
def tr(e,n=3):
    e=sp.expand(e); return sum(e.coeff(T,k)*T**k for k in range(n+1))
def S(a,b):
    u=D(a,b);ut=D(a,b,1);ux=D(a,b,0,1)
    d2=D(a,b,2)+2*u*D(a,b,1,1)+u*u*D(a,b,0,2)+(ut+u*ux)*ux
    return (d2+ut*ux)/8
xs=0
for _ in range(4): xs=tr(T/2*D(0,xs/2))
um=lambda b: D(T/2,b)+T**2*S(T/2,b)
Xe=0
for _ in range(4): Xe=tr(T*um(Xe/2))
r=tr(2*D(T/2,xs)+2*T**2*S(T/2,xs)-D(0,0)-D(T,Xe))
g=tr(D(T/2,xs)+T**2*S(T/2,xs)-D(0,0)-T/2*(D(T/2,xs,1)+D(T/2,xs)*D(T/2,xs,0,1)))
for n,e in(('r',r),('stage',g)):
    for k in range(4): print(n,k,sp.factor(e.coeff(T,k)))
    print(n,'u_ttt coeff',sp.expand(e.coeff(T,3)).coeff(c[3,0]))
