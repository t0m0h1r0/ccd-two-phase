import numpy as np,sys
src=open('g.py').read().split("for rho in [(1,1)")[0];exec(src)
print('A')
def circ(k,rin,rout,R=2.):
    # 内 pi=a x^k + rin*x^(k+2)/(4k+4), 外 pi=b x^k+c x^-k + rout*x^(k+2)/(4k+4)
    f=1/(4*k+4);A=np.array([[1,-1,-1],[k/rin,-k/rout,k/rout],[0,k*R**(k-1),-k*R**(-k-1)]])
    y=np.array([(rout-rin)*f,0,-rout*f*(k+2)*R**(k+1)])
    a,b,c=np.linalg.solve(A,y);p=a+rin*f;return p,abs((1/rout-1/rin)*k*p)
for side in '内外':
  for k in (1,2,5):
    v=[]
    for r in (1.,1e2,1e4,1e6):
        p,s=circ(k,*((1/r,1) if side=='内' else (1,1/r)));v.append((s,abs(p)*r))
    print('軽い相',side,'k',k,'s/τ²',['%.4g'%x[0] for x in v],'π̂·r',['%.4g'%x[1] for x in v])
print('B');p=5;k=4*np.pi
def visc(S,rho):
    q,w=quad(S.br);l=q<S.Y;M=np.zeros((3*len(q),S.n));m=len(q);sw=np.sqrt(w)[:,None]
    il=np.where(l)[0];ir=np.where(~l)[0]
    for d,c in ((0,k*k),(1,np.sqrt(2)*k),(2,1.)):
        L=S.L if d==0 else S.L.derivative(d);R=S.R if d==0 else S.R.derivative(d)
        M[d*m+il,:S.nl]=c*L(q[il]);M[d*m+ir,S.nl:]=c*R(q[ir])
    return M*np.r_[sw,sw,sw]
def B(N,rho):
    h=1/N;tau=h*h;d=V*tau;Y=(np.floor(.4*N)+.37)*h
    a=S(N,Y,rho);b=S(N,Y+d,rho);assert a.K==b.K
    g=b.G(1.);q,w=quad(np.r_[b.br,a.br[1:-2]+d,a.br[-1]+d]);l=q<b.Y
    M=a.ev(q-d,w,l);f=b.ev(q,w,l)@g
    Z=np.linalg.qr(a.CR.T,mode='complete')[0][:,a.C.shape[0]:]    # Z の正規直交基底（ρ）
    bb=Z.T@solve_triangular(a.Rf,M.T@f,trans='T')
    Av=visc(a,rho);W=solve_triangular(a.Rf,Av.T,trans='T').T@Z   # a(e,v)=(We).(Wv)
    # <Ae,G>=e' W'W bb ; /|We| -> |W bb|
    return np.linalg.norm(W@bb)/((tau/h**2)*h**.5),np.linalg.norm(W,2)*h
for side in '内外':
  for N in (16,32,64):
    o=[B(N,(1/r,1) if side=='内' else (1,1/r)) for r in (1.,1e2,1e4,1e6)]
    print('軽い相',side,N,'q1',['%.4g'%x[0] for x in o],'q2',['%.4g'%x[1] for x in o],flush=True)
