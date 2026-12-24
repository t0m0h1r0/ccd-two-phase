import sympy as sp, numpy as np
x,y,t=sp.symbols('x y t')
psi=sp.sin(x+sp.Rational(3,10)*t)*sp.cos(2*y-t)+sp.cos(2*x-y)*sp.sin(t+1)/3
u=sp.Matrix([sp.diff(psi,y),-sp.diff(psi,x)])
D=lambda f: sp.diff(f,t)+f.jacobian([x,y])*u
A=D(u);A2=D(A);G=u.jacobian([x,y])*sp.diff(u,t)
f=[sp.lambdify((x,y,t),e,'numpy') for e in (u,A2,G)]
U,Q,W=[(lambda p,s,g=g: np.array(g(p[0],p[1],s),float).ravel()) for g in f]
p=np.array([.37,.81]);t0=.2;R=[]
for k in range(3,9):
    h=2.**-k; xm=p.copy();X=p.copy()
    for _ in range(100): xm=p+h/2*U((p+xm)/2,t0); X=p+h*U((p+X)/2,t0+h/2)
    b=2*U(xm,t0+h/2)-U(p,t0)-U(X,t0+h)
    q1=b+h*h/4*Q(xm,t0+h/2);q2=q1+h*h/4*W(xm,t0+h/2)
    R.append([np.linalg.norm(q1),np.linalg.norm(q2),np.dot(q1,-W(p,t0))/np.dot(W(p,t0),W(p,t0))/(h*h/4)])
R=np.array(R);print(R);print(np.log2(R[:-1,:2]/R[1:,:2]))
