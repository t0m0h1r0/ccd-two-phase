import numpy as np
from scipy.optimize import fsolve
m,M,a0,b0=1.0,2.0,1.0,0.25
for eps in (1e-2,1e-4,1e-6,1e-8):
    F=m-eps; mB1=M+m-eps
    N=F/2*np.array([[1,1],[-1,-1]])
    s0=np.sqrt([m,M]); s1=np.sqrt([eps,mB1])
    # linear in new state x: M1 x - M0 a + N w = 0, w=(s0 a + s1 x)/(s0+s1)
    a=np.array([a0,b0]); A=np.diag([eps,mB1])+N @ np.diag(s1/(s0+s1)); r=np.array([m,M])*a-N @ (s0*a/(s0+s1))
    x=np.linalg.solve(A,r)
    E0=0.5*np.sum(np.array([m,M])*a*a); E1=0.5*np.sum(np.array([eps,mB1])*x*x)
    print(f"eps={eps:.0e} a1={x[0]:.4e} a1*sqrt(eps)={x[0]*np.sqrt(eps):.5f} b1={x[1]:.5f} dE={E1-E0:.1e} dP={np.array([eps,mB1]) @ x-np.array([m,M]) @ a:.1e}")
w_B=(np.sqrt(M)*b0+np.sqrt(M+m)*(M*b0+m*a0)/(M+m))/(np.sqrt(M)+np.sqrt(M+m))
print("predicted limit c =",(a0-w_B)*np.sqrt(m))
# W0 dof with pointwise normal continuity, periodic N x N single phase
for n in (4,8):
    idx=lambda i,j,c:2*((i%n)*n+(j%n))+c
    C=[]
    for i in range(n):
        for j in range(n):
            r=np.zeros(2*n*n); r[idx(i+1,j,0)]+=1; r[idx(i,j,0)]-=1; C.append(r)
            r=np.zeros(2*n*n); r[idx(i,j+1,1)]+=1; r[idx(i,j,1)]-=1; C.append(r)
    rk=np.linalg.matrix_rank(np.array(C)); print(n,"W0 free",2*n*n-rk,"multiplier null",len(C)-rk)
