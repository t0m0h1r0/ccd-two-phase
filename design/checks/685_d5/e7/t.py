import numpy as np
from numpy.polynomial.legendre import leggauss
def G(n,a,b):
    x,w=leggauss(n); return .5*(b-a)*x+.5*(a+b),.5*(b-a)*w
def make(kind,h):
    # psi: u=(psi_y,-psi_x); 速度は 1 の桁、長さ 1 で滑らか。u*T の T=c h^2/h... D~.15h
    if kind=='c':
        c=.15*h
        return (lambda x,y:(c+0*x,.6*c+0*x)),(lambda x,y:(0*x,0*x,0*x,0*x))
    c=.15*h
    # psi=c*( S(y)*(1+.3 sin(x+.2)) - .6*x*... ) 下の端 y0=-h で流れが 0: 因子 s=(y/h+1)^4
    def g(y): s=(y/h+1); return s**4, 4*s**3/h, 12*s**2/h**2
    def a(x,y):  # psi0 = y-.6x+ .5 x y /h*.4 + .3 x^2/h
        return y-.6*x+.2*x*y/h+.3*x*x/h+.1*y*y/h
    def ax(x,y): return -.6+.2*y/h+.6*x/h
    def ay(x,y): return 1+.2*x/h+.2*y/h
    def u(x,y):
        s,s1,_=g(y); return c*(s*ay(x,y)+s1*a(x,y)), -c*s*ax(x,y)
    def Du(x,y):
        s,s1,s2=g(y); A=a(x,y);X=ax(x,y);Y=ay(x,y)
        return c*(s*.2/h+s1*X), c*(s*.2/h+2*s1*Y+s2*A), -c*s*.6/h, -c*(s1*X+s*.2/h)
    return u,Du
def back(u,x,y,s):  # Phi_s^{-1}: mid m = X - s/2 u(m), eta=2m-X
    mx,my=x+0*s,y+0*s
    for _ in range(200):
        a,b=u(mx,my); mx,my=x-.5*s*a,y-.5*s*b
    return 2*mx-x,2*my-y,mx,my
def w(kind,h):
    # w と、eta1 での原始関数 W（W_x = w）
    if kind=='1': return (lambda x,y:1+0*x),(lambda x,y:x+0*y)
    return (lambda x,y:1+.7*x/h-.4*y/h+.5*x*y/h**2+.3*(x/h)**2),(lambda x,y:x+.35*x*x/h-.4*x*y/h+.25*x*x*y/h**2+.1*x**3/h**2)
def direct(u,Du,wf,h,n=40):
    ss,ws=G(n,0,1); ys,wy=G(n,-h,0); F=0
    for s,a in zip(ss,ws):
        ex,ey,mx,my=back(u,0*ys,ys,s); ux,uy=u(mx,my); p,q,r,t=Du(mx,my)
        # d_s x = v + s/2 Dv d_s x
        det=(1-.5*s*p)*(1-.5*s*t)-.25*s*s*q*r
        vx=((1-.5*s*t)*ux+.5*s*q*uy)/det
        F+=a*np.sum(wy*wf(ex,ey)*vx)
    return F
def pre_line(u,W,ylo,h,n=40):
    pass
def curve(f,W,n=40):  # int W d eta2 along t in[0,1], 数値の微分なし: 部分積分せず Chebyshev 補間の微分
    k=np.arange(n+1); t=.5-.5*np.cos(np.pi*k/n)
    P=np.polynomial.chebyshev; c=P.chebfit(2*t-1,np.array([f(z) for z in t]),n)
    x,wt=leggauss(n+5); X=P.chebval(x,c); d=P.chebval(x,P.chebder(c))
    return np.sum(wt*W(X[0],X[1])*d[1])
def run(kind,wk,h):
    u,Du=make(kind,h); wf,W=w(wk,h)
    p=lambda s:np.array(back(u,0.,0.,s)[:2])              # 筋
    line=lambda Y:np.array(back(u,0.,Y,1.)[:2])            # 新しい線 x=0 の逆像
    # (a(0),0): 逆像の線が eta2=0 を通る Y
    from math import inf
    lo,hi=0.,h
    for _ in range(200):
        m=.5*(lo+hi)
        if line(m)[1]<0: lo=m
        else: hi=m
    Y=.5*(lo+hi)
    Jp=curve(p,W); Jl=curve(lambda t:line(t*Y),W)  # 水平の線は d eta2=0
    Lam=abs(Jp+Jl)                                       # p->Phi^{-1}(p)->(a(0),0)->p
    # q: eta1<0, eta2<0, X1>0 の全部（斜めは x が先）。下の端は流れ 0
    # 左の縁 = 逆像の線 Y in[-h,Y]（上へ）、右の縁 = x=0
    Jleft=curve(lambda t:line(-h+t*(h+Y)),W)
    yq,wq=G(40,-h,0); q=np.sum(wq*W(0*yq,yq))-Jleft
    F=direct(u,Du,wf,h)
    if kind=='c': q=F=None
    D=np.hypot(*p(1.))
    return q,Lam,F,D
if __name__=='__main__':
    for h in (1.,): 
        q,L,F,D=run('c','1',h); print('道具 u 一定',L,.15**2*.6/2,abs(L-.15**2*.6/2))
    for wk in ('1','poly'):
        for h in (.5,.25,.125):
            q,L,F,D=run('v',wk,h)
            print(wk,h,'|式-直|/L',abs(q-L-F)/L,' 対照',(q-F)/L,' L/D^2',L/D**2)
