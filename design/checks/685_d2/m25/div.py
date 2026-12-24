import sympy as sp
x,y,t,h=sp.symbols('x y t h')
psi=sp.sin(x+t)*sp.cos(2*y-t)+sp.cos(2*x-y)*sp.sin(t+1)/3
u=sp.Matrix([sp.diff(psi,y),-sp.diff(psi,x)])
J=lambda f:f.jacobian([x,y]); D=lambda f:sp.diff(f,t)+J(f)*u
A=D(u); w=D(A)
div=lambda f:sp.diff(f[0],x)+sp.diff(f[1],y)
s={x:.37,y:.81,t:.2}
G=J(u); tr=(G*G).trace(); Dt=sp.diff(tr,t)+sp.diff(tr,x)*u[0]+sp.diff(tr,y)*u[1]
m=w+G*A
print('div(D_t²u)=',div(w).subs(s).evalf(),' div(D_t²u - A.grad u)=',div(w-G*A).subs(s).evalf(),' div(D_t²u + A.grad u)=',div(m).subs(s).evalf(),' D_t tr(∇u²)=',Dt.subs(s).evalf())
