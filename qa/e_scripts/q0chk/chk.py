import sys, json, math, os
os.environ.setdefault("OMP_NUM_THREADS","1")
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','gb'))
import numpy as np
from gb import SCH
TAU=2*np.pi
def ccd(n):
    th=TAU*np.arange(n)/n; k1,k2=SCH["CCD"](th); idx=np.arange(n); d=(idx[:,None]-idx[None,:])%n
    c1=np.fft.ifft(1j*k1).real; c2=np.fft.ifft(-k2).real
    return n*c1[d], n*n*c2[d]          # D1, D2 (h=1/n)
def ops(n):
    h=1.0/n; D1,D2=ccd(n); I=np.eye(n); S=np.roll(I,1,axis=1); C=0.5*(S+S.T); L=2*I-S-S.T
    R=math.sqrt(15.0)/h*(-11.0*L/45.0-(29.0*I+4.0*C) @ (h*h*D2)/135.0); F6=I+L/24.0+3.0*L @ L/640.0
    return D1,D2,R,F6
class G:
    def __init__(s,y0,A,m,phi): s.y0,s.A,s.m,s.phi=y0,A,m,phi
    def f(s,x): return s.y0+s.A*np.sin(TAU*s.m*x+s.phi)
    def kap(s,x):
        fp=s.A*TAU*s.m*np.cos(TAU*s.m*x+s.phi); fpp=-s.A*(TAU*s.m)**2*np.sin(TAU*s.m*x+s.phi); return fpp/(1+fp**2)**1.5
    def F(s,x): return s.y0*x-s.A*np.cos(TAU*s.m*x+s.phi)/(TAU*s.m)
def gof(s): return s/np.sqrt(1+s*s)
def row(n,g):
    h=1.0/n; x=(np.arange(n)+0.5)*h; xe=np.arange(n+1)*h
    H=(g.F(xe[1:])-g.F(xe[:-1]))/h; D1,D2,R,F6=ops(n); f=F6 @ H; kex=g.kap(x); sc=np.abs(kex).max(); out={}
    def e3(Q):
        p,q=D1 @ Q,D2 @ Q; return q/(1+p*p)**1.5
    sp,sm=(D1+R) @ f,(D1-R) @ f; a=0.5*(gof(sp)+gof(sm)); b=0.5*(gof(sp)-gof(sm)); k4=D1 @ a-R @ b
    for name,kk in (("E3a",e3(H)),("E3b",e3(f)),("E4",k4)):
        e=kk-kex; out[name+"_L2"]=float(np.sqrt(np.mean(e*e))/sc); out[name+"_Linf"]=float(np.abs(e).max()/sc)
    out["E4_eta_x"]=float(abs(k4 @ (D1 @ f))/np.abs(k4).sum()); out["kmax"]=float(sc); return out
def word(E,ns):
    # last two pairs
    s=[math.log2(E[-3]/E[-2]),math.log2(E[-2]/E[-1])]
    if min(E[-3:])<=1e-12: return "丸め水準"
    if min(s)>=1.8 and abs(s[0]-s[1])<=0.4: return "傾き4" if min(s)>=3.6 else "傾き2"
    if all(0.7<=q<=1.3 for q in s): return "1次"
    if all(-0.3<=q<=0.3 for q in s): return "収束せず"
    return "読めない"
d=json.load(open(__import__('os').environ['Q0_MAIN_JSON']))
bad=[];tot=0;noise=0;maxrel=0.0
def cmp(mine,theirs,key):
    global tot,noise,maxrel
    tot+=1
    if max(abs(mine),abs(theirs))<1e-8:
        noise+=1
        return abs(mine)<=1e-8 and abs(theirs)<=1e-8
    r=abs(mine-theirs)/abs(theirs); maxrel=max(maxrel,r); return r<=1e-3
for r in d["graph"]+d["short"]:
    g=G(r['y0'],r['A'],r['m'],r['phi']); m=row(r['n'],g)
    for k in ("E3a_L2","E3a_Linf","E3b_L2","E3b_Linf","E4_L2","E4_Linf","E4_eta_x"):
        if not cmp(m[k],r[k],k): bad.append((r['n'],r['A'],r['m'],r['phi'],k,m[k],r[k]))
for r in d["eta"]:
    n=r['n']; h=1/n; D1,D2,R,F6=ops(n); j=np.arange(n); f=0.5*h*np.sin(math.pi*j/2+math.pi/8)
    sp,sm=(D1+R) @ f,(D1-R) @ f; a=0.5*(gof(sp)+gof(sm)); b=0.5*(gof(sp)-gof(sm)); k4=D1 @ a-R @ b; eta=abs(k4 @ (D1 @ f))/np.abs(k4).sum()
    tot+=1
    if abs(eta-r['eta_x'])/r['eta_x']>1e-3: bad.append(("eta",n,eta,r['eta_x']))
print("CHECK2: compared %d values (%d at noise level <1e-8), max rel diff of non-noise = %.2e, mismatches=%d"%(tot,noise,maxrel,len(bad)))
for b in bad[:20]: print("  MISMATCH",b)
# CHECK3 words
rows=d["graph"]
for A in (0.05,0.1,0.3):
    for meth in ("E1","E3a","E3b","E4"):
        ws=[]
        for k in range(4):
            rr=[r for r in rows if abs(r['A']-A)<1e-12 and abs(r['y0']-(0.5+(k/4.0+0.1)/r['n']))<1e-12]
            rr=sorted(rr,key=lambda r:r['n']); E=[r[meth+"_Linf"] for r in rr]; ws.append(word(E,[r['n'] for r in rr]))
        print("A=%.2f %-4s words per phase:"%(A,meth),ws)
# CHECK4 circle fractions (exact chord integration) counts & area
from scipy.integrate import quad
def frac(n,R,xc,yc):
    h=1.0/n; tot=0.0; cut=0; fr=np.zeros((n,n))
    for i in range(n):
        for j in range(n):
            x0,x1,y0,y1=i*h,(i+1)*h,j*h,(j+1)*h
            dmin=math.hypot(max(x0-xc,0,xc-x1),max(y0-yc,0,yc-y1)); dmax=math.hypot(max(abs(x0-xc),abs(x1-xc)),max(abs(y0-yc),abs(y1-yc)))
            if dmax<=R: fr[i,j]=1.0
            elif dmin>=R: fr[i,j]=0.0
            else:
                def ch(x):
                    w=R*R-(x-xc)**2
                    if w<=0: return 0.0
                    s=math.sqrt(w); return max(0.0,min(y1,yc+s)-max(y0,yc-s))
                pts=[p for p in (xc-R,xc+R,xc-math.sqrt(max(R*R-(y0-yc)**2,0)),xc+math.sqrt(max(R*R-(y0-yc)**2,0)),xc-math.sqrt(max(R*R-(y1-yc)**2,0)),xc+math.sqrt(max(R*R-(y1-yc)**2,0)),xc) if x0<p<x1]
                v,_=quad(ch,x0,x1,points=pts or None,epsabs=1e-15,epsrel=1e-13,limit=200); fr[i,j]=v/(h*h)
    return fr
for n in (8,32):
    r0=[r for r in d["circle"] if r['n']==n][0]; fr=frac(n,0.25,r0['xc'],r0['yc']); cut=int(((fr>0)&(fr<1)).sum())
    print("CHECK4 n=%d: area err %.2e  cut cells (mine)=%d  stats(G: h+f+a+c)=%d"%(n,abs(fr.sum()/n**2-math.pi*0.0625),cut,sum(r0['stats'].values())))
