# C：D 7880325306 の 3 節の補題と次元の不等式の独立の確かめ：斜めの直線 y=s+m x（m=1/3）の鎖の上の空間の次元（厳密な有理数・素数 p での階数）
import sys,io,contextlib,math
sys.path.insert(0,'.')
from fractions import Fraction as F
with contextlib.redirect_stdout(io.StringIO()):
    import s202_thin_film_exact as E
E.N=64
P=(1<<61)-1
cache={}
def poly0(c):
    if c not in cache: cache[c]=E.phi_cell(0,c%64)
    return cache[c]
def dpol(p): return [k*p[k] for k in range(1,len(p))] or [F(0)]
def phi(i,X,der=0):   # φ̃_i(X)（無限の格子）
    u=X-i; c=u.numerator//u.denominator; t=u-c
    if c<-3 or c>2: return F(0)
    p=poly0(c)
    for _ in range(der): p=dpol(p)
    return sum(co*t**k for k,co in enumerate(p))
def modp(x): return (x.numerator%P)*pow(x.denominator%P,P-2,P)%P
def rank_mod(M):
    M=[r[:] for r in M]; rk=0; ncol=len(M[0]) if M else 0
    for c in range(ncol):
        piv=None
        for r in range(rk,len(M)):
            if M[r][c]%P: piv=r;break
        if piv is None: continue
        M[rk],M[piv]=M[piv],M[rk]
        inv=pow(M[rk][c],P-2,P)
        M[rk]=[x*inv%P for x in M[rk]]
        for r in range(len(M)):
            if r!=rk and M[r][c]%P:
                f=M[r][c]; M[r]=[(x-f*y)%P for x,y in zip(M[r],M[rk])]
        rk+=1
    return rk
m=F(1,3); s=F(537,100)
# 鎖：線に沿って x を進め、通る y のセル（x のセル cx と y のセル cy の組）を順に並べる
def chain(K,x0=F(4)):
    cells=[]; x=x0
    while len(cells)<K:
        y=s+m*x; cell=(x.numerator//x.denominator,(y.numerator//y.denominator))
        if not cells or cells[-1]!=cell: cells.append(cell)
        # 次の境界（x の整数または y の整数）まで進める
        nx=F(int(x//1)+1); ny=F(int((s+m*x)//1)+1); xx=(ny-s)/m
        x=min(nx,xx)+F(1,10**6)
    return cells[:K]
def points(cells):
    E_pts=[];L_pts=[]
    for (cx,cy) in cells:
        for a in range(1,8):
            for b in range(1,8): E_pts.append((cx+F(a,8),cy+F(b,8)))
        # 線の上の点：このセルの中の線分（x 区間）
        xlo=max(F(cx),(F(cy)-s)/m); xhi=min(F(cx+1),(F(cy+1)-s)/m)
        for q in range(1,13): 
            x=xlo+(xhi-xlo)*F(q,13); L_pts.append((x,s+m*x))
    return E_pts,L_pts
def cols(kind,cells):
    xs=[c[0] for c in cells]; ys=[c[1] for c in cells]
    I=range(min(xs)-3,max(xs)+5); J=range(min(ys)-3,max(ys)+5)
    out=[]
    for i in I:
        for j in J:
            if kind=='u':   out.append((i,0,j,1))   # φ̃_i(x)·φ̃_j′(y)
            elif kind=='v': out.append((i,1,j,0))   # φ̃_i′(x)·φ̃_j(y)
            elif kind=='p': out.append((i,1,j,1))   # φ̃_i′(x)·φ̃_j′(y)
    if kind=='p': out.append(('one',))
    return out
def val(col,X,Y):
    if col[0]=='one': return F(1)
    i,dx,j,dy=col
    return phi(i,X,dx)*phi(j,Y,dy)
def mat(cs,pts): return [[modp(val(c,X,Y)) for c in cs] for (X,Y) in pts]
if __name__=="__main__":
    print("K  dim(u 空間の鎖への制限)  u の跳びの零空間  法線だけの連続  圧力 D_p  （D：20／50+3(K−1)／25+5(K−1)）",flush=True)
    for K in range(1,9):
        cells=chain(K); Ep,Lp=points(cells)
        cu=cols('u',cells); cv=cols('v',cells); cp=cols('p',cells)
        Eu=mat(cu,Ep); Lu=mat(cu,Lp); Ev=mat(cv,Ep); Lv=mat(cv,Lp); Ep_=mat(cp,Ep)
        ru=rank_mod(Eu); nu=ru-rank_mod(Lu)
        # 法線だけ：(g_u,g_v)、拘束 −m g_u + g_v = 0
        Euv=[r+[0]*len(cv) for r in Eu]+[[0]*len(cu)+r for r in Ev]
        mm=modp(m)
        Luv=[[(-mm*x)%P for x in ru_]+rv for ru_,rv in zip(Lu,Lv)]
        nn=rank_mod(Euv)-rank_mod(Luv)
        dp=rank_mod(Ep_)
        print("%d  %d  %d  %d  %d  （D：20／%d／%d）"%(K,ru,nu,nn,dp,50+3*(K-1),25+5*(K-1)),flush=True)
    print("done")
