import os,sys
os.environ['OMP_NUM_THREADS']='1';os.environ['OPENBLAS_NUM_THREADS']='1'
_b=os.path.dirname(os.path.abspath(__file__));sys.path[:0]=[_b+'/../'+k for k in ('m8','m7','m3')];os.chdir(_b+'/../m7')
import numpy as np,scipy.linalg as sl,sympy as sy
from pv3 import G
from scipy.interpolate import BSpline
Mod=G['Mod'];B3=BSpline.basis_element([-2,-1,0,1,2],extrapolate=False);_d=[B3,B3.derivative(),B3.derivative(2)]
f=lambda x,k=0:np.nan_to_num(_d[k](x))
a1,a2=.445948490915965,.091576213509771;BC=np.array([p for a in (a1,a2) for p in ((a,a,1-2*a),(a,1-2*a,a),(1-2*a,a,a))]);BW=np.r_[[.223381589678011]*3,[.109951743655322]*3]
# 滑らかな場: 円の周で接線だけ
X_,Y_,R_=sy.symbols('x y R');r2=X_**2+Y_**2
psi=.12*(1-r2/sy.Rational(48,100)**2)**6*(1+(r2-R_**2)/R_**2*(.5*X_/R_+.4*X_*Y_/R_**2+.3*Y_/R_))
_u=(sy.diff(psi,Y_),-sy.diff(psi,X_));_e=[*_u,2*sy.diff(_u[0],X_),sy.diff(_u[0],Y_)+sy.diff(_u[1],X_)]
_F=[sy.lambdify((X_,Y_,R_),e,'numpy') for e in _e]
def ev(p,R,ks): i=(p**2).sum(1)<.48**2;return np.array([np.where(i,_F[k](p[:,0],p[:,1],R),0.) for k in ks]).T
w=lambda p,R:ev(p,R,(0,1));Dw=lambda p,R:ev(p,R,(2,3))   # 2D11, 2D12 (2D22=-2D11)
MU=.1;ETA=24.;U=np.array([.6,.4])
def back(r,R,s,n=4):
    for _ in range(n):
        q=-s/n;k1=w(r,R);k2=w(r+q/2*k1,R);k3=w(r+q/2*k2,R);k4=w(r+q*k3,R);r=r+q/6*(k1+2*k2+2*k3+k4)
    return r
class Cf:
    def __init__(s,N,c,R,mt=1,useS=1):
        s.N,s.c,s.R=N,np.array(c),R;m=s.m=Mod(N,*c,R);h=s.h=1/N;X=m.X
        s.inn=np.array([np.hypot(*(X[q].mean(0)-s.c))<R and all(np.hypot(*(X[i]-s.c))<R+1e-9 for i in q) for q in m.P])
        nt=len(m.tri);nv=len(X);s.A=np.array([t[2] for t in m.tri]);assert s.A.min()>0
        s.pc=np.array([t[0] for t in m.tri]);s.ph=s.inn[s.pc];s.V=np.zeros((nt,2,nv));s.T=np.zeros((nt,3,2))
        for t,(k,i,A,c_,v) in enumerate(m.tri):
            q=m.P[k]
            for a,d in enumerate(q): s.V[t,:,d]+=v[:,a]
            Pa,Pb=X[q[i]],X[q[(i+1)%len(q)]];s.T[t]=Pa,Pb,3*c_-Pa-Pb
        s.fr=np.setdiff1d(np.arange(nv),m.bd);s.V=s.V[:,:,s.fr];s.sv=np.sqrt(np.einsum('t,tcd,tcd->d',s.A,s.V,s.V));s.V/=s.sv
        s.ar=np.bincount(s.pc,s.A,len(m.P));s.S=[(i,j) for i in range(2,N-1) for j in range(2,N-1)] if useS else []
        s.nS=len(s.S);s.nV=len(s.fr);s.p=np.einsum('qa,tac->tqc',BC,s.T).reshape(-1,2);s.w=np.outer(s.A,BW).ravel();s.t=np.repeat(np.arange(nt),6)
        if s.nS: s.ij=np.array(s.S,float)
        C=np.zeros((0,s.nV))
        if mt:
            K=int(2*np.pi*R/(2*h));C=np.zeros((K,s.nV));cr=lambda a,b:a[0]*b[1]-a[1]*b[0]
            for e in m.arcs:
                q=m.Es[e];a,b=sorted(e);d=X[b]-X[a];l=np.linalg.norm(d);tv=d/l
                if cr(X[a]-s.c,d)<0: tv=-tv
                ta,tb=m.tidx[q[0]],m.tidx[q[1]]
                if not s.inn[q[0][0]]: ta,tb=tb,ta
                j=tv @ s.V[ta]-tv @ s.V[tb]
                for g in (.5-.5/3**.5,.5+.5/3**.5):
                    pp=X[a]+g*d-s.c;u=(np.arctan2(pp[1],pp[0])%(2*np.pi))/(2*np.pi)*K;k0=int(u)%K;z=u-int(u);C[k0]+=.5*l*(1-z)*j;C[(k0+1)%K]+=.5*l*z*j
            C/=np.linalg.norm(C,axis=1)[:,None]
        s.C=C;s.Q2=np.linalg.qr(C.T,mode='complete')[0][:,len(C):] if len(C) else np.eye(s.nV)
    def Sv(s,p,D=0):
        if not s.nS: return np.zeros((len(p),2,0))
        x=p[:,:1]*s.N-s.ij[:,0];y=p[:,1:]*s.N-s.ij[:,1];h=s.h   # psi = h f f
        if D: return np.stack([2*f(x,1)*f(y,1)/h,(f(x)*f(y,2)-f(x,2)*f(y))/h],1)
        return np.stack([f(x)*f(y,1),-f(x,1)*f(y)],1)
    def rows(s,p,t): return np.concatenate([s.Sv(p),s.V[t] @ s.Q2],2)
    def read(s,co,p,ph):
        t=s.find(p,ph);a,b=co;return s.Sv(p) @ a+s.V[t] @ b
    def find(s,p,ph):
        if not hasattr(s,'L'): s.L=np.linalg.inv(np.concatenate([s.T.transpose(0,2,1),np.ones((len(s.T),1,3))],1)); s.H=1/np.linalg.norm(s.L[:,:,:2],axis=2)
        o=np.zeros(len(p),int)
        for P in (0,1):
            I=np.where(s.ph==P)[0];J=np.where(ph==P)[0]
            for q in np.array_split(J,max(1,len(J)//400)):
                if len(q): b=np.einsum('tac,pc->pta',s.L[I],np.c_[p[q],np.ones(len(q))])*s.H[I];o[q]=I[b.min(2).argmax(1)]  # 外なら距離で一番近い
        return o
    def sfit(s):
        if not s.nS: s.a0=np.zeros(0)
        elif not hasattr(s,'a0'):
            q=np.sqrt(s.w)[:,None,None];s.a0=sl.lstsq((q*s.Sv(s.p)).reshape(-1,s.nS),(q[:,:,0]*w(s.p-s.c,s.R)).ravel())[0]
        return s.a0
    def proj(s,x,p=None):       # x: 点の値。y = s0 + 直し
        p=s.p if p is None else p;a0=s.sfit();q=np.sqrt(s.w)[:,None];M=(q[:,:,None]*s.rows(p,s.t)).reshape(2*len(p),-1);n=np.linalg.norm(M,axis=0);M/=n
        z=sl.lstsq(M,(q*(x-s.Sv(p) @ a0)).ravel(),cond=1e-12,lapack_driver='gelsy',overwrite_a=True)[0]/n
        return a0+z[:s.nS],s.Q2 @ z[s.nS:]
    def visc(s):                # A と、滑らかな w の荷重（厳密な応力の面の項つき、Γ も含む）
        m=s.m;q=np.sqrt(s.w)[:,None,None];n=s.nS+s.nV;D=s.Sv(s.p,1);A=np.zeros((n,n));E=(q*D).reshape(-1,s.nS);A[:s.nS,:s.nS]=MU*E.T @ E;l=np.zeros(n);l[:s.nS]=MU*np.einsum('p,pc,pcs->s',s.w,Dw(s.p-s.c,s.R),D)
        Pp=[];Wd=[];JJ=[];co=[]
        for r,ft in enumerate(m.ft):
            if ft[0]=='e':
                a,b=sorted(ft[1]);Pa,Pb=m.X[a],m.X[b];e=m.Es[ft[1]];t1=m.tidx[e[0]];t2=m.tidx[e[1]] if len(e)>1 else None
            else: k,i=ft[1:];q0=m.P[k];t1=m.tidx[(k,i)];t2=m.tidx[(k,(i-1)%len(q0))];Pa=m.X[q0[i]];Pb=s.T[t1][2]
            d=Pb-Pa;L=np.linalg.norm(d);tv=d/L;nn=np.array([tv[1],-tv[0]]);nn*=np.sign(nn @ ((Pa+Pb)/2-s.T[t1].mean(0)))
            j=tv @ s.V[t1]-(tv @ s.V[t2] if t2 is not None else 0);arc=ft[0]=='e' and ft[1] in m.arcs
            # t·(2D n) = D11(t1n1 - t2n2) + D12(t1n2+t2n1)、D11,D12 は 2 倍の値
            cf=np.array([tv[0]*nn[0]-tv[1]*nn[1],tv[0]*nn[1]+tv[1]*nn[0]])
            for g,wg in ((.5-.6**.5/2,5/18),(.5,8/18),(.5+.6**.5/2,5/18)): Pp.append(Pa+g*d);Wd.append((wg*L,0 if arc else 1));JJ.append(j);co.append(cf)
        Pp=np.array(Pp);Wd=np.array(Wd);JJ=np.array(JJ);co=np.array(co);sg=np.einsum('pc,pcs->ps',co,s.Sv(Pp,1));W=Wd[:,0]*Wd[:,1]
        X_=-MU*sg.T @ (W[:,None]*JJ);A[:s.nS,s.nS:]=X_;A[s.nS:,:s.nS]=X_.T;A[s.nS:,s.nS:]=ETA*MU/s.h*JJ.T @ (W[:,None]*JJ)
        l[s.nS:]=-MU*JJ.T @ (Wd[:,0]*(co*Dw(Pp-s.c,s.R)).sum(1))
        Z=sl.block_diag(np.eye(s.nS),s.Q2);return Z.T @ A @ Z,Z.T @ l
    def stage(s,yn,tau,wd):     # (2/tau)(y-yn)+A y = (1/tau) wd + 荷重
        A,l=s.visc();q=np.sqrt(s.w)[:,None];M=(q[:,:,None]*s.rows(s.p,s.t)).reshape(2*len(s.p),-1);a0=s.sfit();z0=np.r_[a0,np.zeros(s.Q2.shape[1])]
        K=2/tau*M.T @ M+A;r=M.T @ (q*(2/tau*(yn-s.Sv(s.p) @ a0)+wd/tau)).ravel()+l-A @ z0;d=1/np.sqrt(np.diag(K));K=K*d*d[:,None];ee,Q=np.linalg.eigh(K);s.emin=ee[0]
        k=ee>1e-13;sol=lambda b:Q[:,k] @ ((Q[:,k].T @ b)/ee[k]);y=sol(d*r);y+=sol(d*r-K @ y);z=d*y+z0;return z[:s.nS],s.Q2 @ z[s.nS:]
def one(N,c,R,mt=1,useS=1,seed=0):
    h=1/N;tau=h*h/2;c=np.array(c);C1=Cf(N,c,R,mt,useS);Cm=Cf(N,c-U*tau/2,R,mt,useS);Cs=Cf(N,c-U*tau/2+h**4*np.array([.6,-.8]),R,mt,useS);C0=Cf(N,c-U*tau,R,mt,useS)
    y0=C0.proj(w(C0.p-C0.c,R))
    def st(Cx):
        r=Cx.p-Cx.c if Cx is Cm else Cx.p-Cm.c;rn=back(r,R,tau/2);rp=back(r,R,-tau/2);return Cx.stage(C0.read(y0,rn+C0.c,Cx.ph[Cx.t]),tau,w(rp,R)-w(rn,R))
    ym=st(Cm);ys=st(Cs)
    def inp(p,Cx,yx): r=p-c;ph=C1.ph[C1.t];return 2*Cx.read(yx,back(r,R,tau/2)+Cm.c,ph)-C0.read(y0,back(r,R,tau)+C0.c,ph)
    rng=np.random.default_rng(seed);a=2*np.pi*rng.random(len(C1.A));sh=C1.p+h**5*np.c_[np.cos(a),np.sin(a)][C1.t]
    ww=w(C1.p-c,R)
    o={'I0':C1.proj(ww*C1.ph[C1.t][:,None]),'I1':C1.proj(ww),'I2':C1.proj(inp(C1.p,Cm,ym)),'I3':C1.proj(inp(sh,Cs,ys),sh)}
    er={k:np.linalg.norm(C1.Sv(C1.p) @ a_+C1.V[C1.t] @ b_-(ww if k!='I0' else ww*C1.ph[C1.t][:,None]),axis=1) for k,(a_,b_) in o.items()}
    chk=max(abs(C1.C @ b_).max()/max(abs(b_).max(),1e-300) for _,b_ in o.values()) if mt else 0
    return C1,er,chk,(Cm.emin,Cs.emin)
def meas(C1,er,k):               # 小片 k
    h=C1.h;pt=C1.pc[C1.t]==k;x=C1.p[pt].mean(0);big=(C1.A[C1.t]>.05*h*h)&(np.hypot(*(C1.p-x).T)<1.5*h)
    return {i:(e[pt].max(),np.sqrt((C1.w*e*e)[big].sum()/C1.w[big].sum()),np.sqrt((C1.w*e*e).sum())) for i,e in er.items()}
def caps(C1):
    o=[]
    for d in ((1,0),(0,1),(-1,0),(0,-1)):
        q=C1.c+C1.R*np.array(d);I=[k for k in np.where(C1.inn)[0] if min(np.hypot(*(C1.m.X[i]-q)) for i in C1.m.P[k])<1e-9];o.append(min(I,key=lambda k:C1.ar[k]))
    return o
if __name__=='__main__':
    # 道具
    for N in (8,):
        C=Cf(N,(.5131,.4873),.2613);a=np.random.default_rng(1).standard_normal(C.nS);u,v=C.proj(C.Sv(C.p) @ a);A,l=C.visc()
        print('道具 面積 %.1e、S の元の再現 %.1e、粘性の最小の固有値/最大 %.1e、読みの一致 %.1e'%(C.A.sum()-1,abs(C.Sv(C.p) @ (u-a)+C.V[C.t] @ v).max(),np.linalg.eigvalsh(A)[0]/np.linalg.eigvalsh(A)[-1],(C.find(C.p,C.ph[C.t])!=C.t).mean()))
        g=np.linspace(0,6,9);p=.26*np.c_[np.cos(g),np.sin(g)];print('  円の周の法線の速さ %.1e、周の速さ %s、運びの半径の外れ %.1e'%(abs((w(p,.26)*p).sum(1)).max(),np.hypot(*w(p,.26).T).round(2)[:4],abs(np.hypot(*back(p,.26,.01).T)-.26).max()))
        e=1e-5;pp=p+.03;dn=(w(pp+[e,0],.26)-w(pp-[e,0],.26))/(2*e);dy=(w(pp+[0,e],.26)-w(pp-[0,e],.26))/(2*e);print('  発散 %.1e、2D の外れ %.1e'%(abs(dn[:,0]+dy[:,1]).max(),abs(np.c_[2*dn[:,0],dy[:,0]+dn[:,1]]-Dw(pp,.26)).max()))
    for N in (8,16):
        C1,er,chk,em=one(N,(.5131,.4873),.2613);print('  1 歩 N',N,'‖y−w‖',{k:'%.2e'%np.sqrt((C1.w*e*e).sum()) for k,e in er.items()},'拘束の残り %.0e'%chk,'段の最小の固有値 %.1e %.1e'%em,flush=True)
