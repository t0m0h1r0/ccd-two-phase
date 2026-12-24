import sys,os,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import m1
from m1 import *
def setup2(row,N,nq=10):
    r=np.array([1,1.5,.7]);wd=np.tile(r,N//3);b=np.concatenate([[0],np.cumsum(wd/wd.sum())[:-1]])
    s=Sp(N,b,nq);M=s.space([3]*N);sm=[2]*N if row=="B" else [3]*N
    if row=="F": sm[N//3]=2
    Z=s.space(sm);s.Z=Z;s.M=M;s.D=s.der();s.tau=s.h**2/2;s.n=int(round(TEND/s.tau))
    s.AM=NU*(s.D@M).T@(s.D@M);s.AM=(s.AM+s.AM.T)/2
    s.wA,s.wB=s.load(A),s.load(Bf);s.fA=s.load(lambda x:-NU*A(x,2));s.fB=s.load(lambda x:-NU*Bf(x,2));return s
def show(name,R):
    print("==",name,[r["N"] for r in R])
    for k in R[0]:
        if k=="N":continue
        v=[x[k] for x in R];print(f"  {k:7s}",*[f"{x:.3e}" for x in v]," 傾き",*[f"{np.log(v[i]/v[i+1])/np.log(R[i+1]['N']/R[i]['N']):.2f}" for i in range(len(v)-1)])
out={}
for row in "BF":
    R=[]
    for N in(12,24,48,96):
        s=setup2(row,N);Y=run(s,row);r=norms(s,errs(s,Y));r["N"]=N;y0=Y[0]
        r["alt"]=2*np.linalg.norm(y0-s.Z.T@(s.M@(s.M.T@(s.Z@y0))))/s.tau;R.append(r)
    show(row+"'",R);out[row+"p"]=R
R=[]
for N in(24,32,48,64,96):
    s=setup("E",N);e=errs(s,run(s,"E"));r=norms(s,e);r.pop("e");d=np.linalg.norm(np.diff(e,axis=0),axis=1)/s.tau;print("E argmax step",N,int(d.argmax()))
    one=s.load(lambda x:1+0*x);s.wA=one;s.wB=0*one;s.fA=0*one;s.fB=0*one
    sv=m1.w,m1.F;m1.w=lambda s,t:s.wA;m1.F=lambda s,t:0*s.wA
    e=np.array([y-s.Z.T@one for y in m1.run(s,"E")]);m1.w,m1.F=sv
    f=norms(s,e);r["floor_max"]=f["maxL2"];r["floor_L2L2"]=f["L2L2"];r["N"]=N;R.append(r)
show("E+floor",R);out["E"]=R
json.dump(out,open("m2.json","w"),default=float,indent=1)
