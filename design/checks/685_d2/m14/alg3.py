import sympy as sp
x,y,b=sp.symbols("x y b"); I=lambda f,v: sp.integrate(sp.expand(sp.expand_trig(f)),(v,0,2*sp.pi))
A=sp.sin(x); f=lambda B: sp.simplify(I(sp.diff(A,x,6)*A**3,x)*I(B*sp.diff(B,y)**3,y))
print("TG sin sin:",f(sp.sin(y))); print("sin x (sin y + b cos 3y):",sp.expand(f(sp.sin(y)+b*sp.cos(3*y))))
B=sp.sin(y)+b*sp.cos(3*y); print("shear psi=B(y): integrand 6th x-derivative = 0")
