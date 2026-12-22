"""研究 #482 B 7971328751：小片ごとに P0＋歪み 1 本、面と弧は法線だけの乗数。平らな界面（45°・薄い帯・長い帯）の力積の一意性と増幅（C）。
周期の箱 [0,1]²、小片＝セル∩相の連結な多角形（切り抜きは厳密、積分は多角形の辺の Gauss）。CREST の方式でも CCD でもない小さい模型。
入力：ρ_i = R(v_i)/‖v_i‖（小片ごとに正規直交の基底 v_i）。出力：乗数 λ（線分の平均の力積/長さ）＝最小二乗の解 Pρ。"""
import numpy as np, sys
GX,GW=np.polynomial.legendre.leggauss(6); T=(GX+1)/2; W=GW/2
def clip(poly,n,c,label):
    """n·x<=c の側を残す。poly=[(点, その点から次の点への辺の札)]"""
    out=[];m=len(poly)
    for k in range(m):
        p,l=poly[k];q,_=poly[(k+1)%m]
        a=n@p-c;b=n@q-c
        if a<=0:
            out.append((p,l))
            if b>0: out.append((p+(q-p)*a/(a-b),label))
        elif b<=0: out.append((p+(q-p)*a/(a-b),l))
    res=[]
    for k,(p,l) in enumerate(out):
        if np.linalg.norm(out[(k+1)%len(out)][0]-p)>1e-12: res.append((p,l))
    return res
def pieces(N,n,c0,width,period):
    """相 L = {0 <= n·x - c0 < width (mod period)}。セルごとに帯を切る。"""
    h=1.0/N;n=np.array(n,float);out=[]
    for i in range(N):
        for j in range(N):
            sq=[(np.array(p,float)*h,l) for p,l in (((i,j),'S'),((i+1,j),'E'),((i+1,j+1),'N'),((i,j+1),'W'))]
            vals=[n@p for p,_ in sq]
            cuts=[]
            for k in range(int(np.floor((min(vals)-c0)/period))-1,int(np.ceil((max(vals)-c0)/period))+2):
                cuts+= [(c0+k*period,('I',0,k),0),(c0+k*period+width,('I',1,k),1)]
            cuts.sort()
            for (a,la,ea),(b,lb,eb) in zip(cuts[:-1],cuts[1:]):
                ph=0 if ea==0 else 1
                P=clip(sq,-n,-a,la); P=clip(P,n,b,lb) if P else P
                if len(P)<3: continue
                x=np.array([p for p,_ in P]); r=x-x[0]
                area=0.5*abs(np.sum(r[:,0]*np.roll(r[:,1],-1)-r[:,1]*np.roll(r[:,0],-1)))
                if area<1e-9*h*h: continue
                out.append((i,j,ph,P))
    return out
def build(N,n,c0,width,period,extra=()):
    h=1.0/N;n=np.array(n,float);unit=np.linalg.norm(n)
    cols={};info=[];rows=[]
    def col(key,L,kind):
        if key not in cols: cols[key]=len(cols); info.append((L,kind))
        return cols[key]
    for i,j,ph,P in pieces(N,n,c0,width,period):
        o=P[0][0]; edges=[]
        for k,(p,l) in enumerate(P):
            q=P[(k+1)%len(P)][0]; d=q-p; L=np.linalg.norm(d)
            nn=np.array([d[1],-d[0]])/L       # 反時計回りの外向き
            x=p[None,:]+d[None,:]*T[:,None]-o
            edges.append((x,nn,W*L,l,(p+q)/2,L))
        # Green：面積・重心・2 次モーメント
        mom=lambda f: sum(np.sum(f(x[:,0],x[:,1])*nn[0]*w) for x,nn,w,*_ in edges)
        A=mom(lambda x,y:x)
        xc=mom(lambda x,y:x*x/2)/A
        yc=sum(np.sum(x[:,1]**2/2*nn[1]*w) for x,nn,w,*_ in edges)/A
        tests=[lambda x,y:(1+0*x,0*x),lambda x,y:(0*x,1+0*x),lambda x,y:(x-xc,-(y-yc))]
        if 'S2' in extra: tests.append(lambda x,y:(y-yc,x-xc))
        if 'D' in extra: tests.append(lambda x,y:(x-xc,y-yc))
        if 'R' in extra: tests.append(lambda x,y:(-(y-yc),x-xc))
        # 小片の上の Gram（扇形の三角形分割で厳密）
        pts=[p-o for p,_ in P]; g=np.zeros((len(tests),len(tests)))
        for k in range(1,len(pts)-1):
            a,b,c=pts[0],pts[k],pts[k+1]
            ar=0.5*abs((b-a)[0]*(c-a)[1]-(b-a)[1]*(c-a)[0])
            for q in ((a+b)/2,(b+c)/2,(c+a)/2):
                V=np.array([v(q[0],q[1]) for v in tests],float); g+=ar/3*(V@V.T)
        ew,ev=np.linalg.eigh(g); S=(ev/np.sqrt(ew)).T
        B=[dict() for _ in tests]
        for x,nn,w,l,mid,L in edges:
            if L<1e-11: continue
            if isinstance(l,tuple):      # 界面の辺：(セル, どの界面) で 1 つ、L と H で共有
                key=('a',i,j,l[1],l[2])
                sgn=1.0 if ph==0 else -1.0
                c=col(key,L,'arc')
                for t,v in enumerate(tests):
                    vx,vy=v(x[:,0],x[:,1]); B[t][c]=B[t].get(c,0)+np.sum((vx*nn[0]+vy*nn[1])*w)
            else:                        # セルの面の上の線分：両隣で共有
                axis=0 if l in 'EW' else 1
                fi,fj=(i,j)
                if l=='W': fi=(i-1)%N
                if l=='S': fj=(j-1)%N
                s=mid[1-axis]-(j if axis==0 else i)*h
                key=('f',axis,fi,fj,ph,int(round(s/h*1e7)))
                c=col(key,L,'face')
                for t,v in enumerate(tests):
                    vx,vy=v(x[:,0],x[:,1]); B[t][c]=B[t].get(c,0)+np.sum((vx*nn[0]+vy*nn[1])*w)
        for t in range(len(tests)):
            row={}
            for u in range(len(tests)):
                for c,val in B[u].items(): row[c]=row.get(c,0)+S[t,u]*val
            rows.append(row)
    M=np.zeros((len(rows),len(cols)))
    for r,row in enumerate(rows):
        for c,val in row.items(): M[r,c]=val
    return M,cols,info
def measure(M,cols,info,h):
    L=np.array([a for a,_ in info])
    s=np.linalg.svd(M/np.linalg.norm(M,axis=0),compute_uv=False); rank=int((s>1e-9*s[0]).sum()); null=M.shape[1]-rank
    # 重み：‖λ‖² = Σ λ² ℓ h（界面の辺は両側で同じ）。定数を除く
    w=np.sqrt(L*h); Mw=M/w
    U,sv,Vt=np.linalg.svd(Mw,full_matrices=False)
    k=int((sv>1e-9*sv[0]).sum())
    Q=Vt[:k].T/sv[:k]                      # μ = w λ の感度（U の回転を除く）
    one=w/np.linalg.norm(w); Q=Q-np.outer(one,one@Q)
    C=np.linalg.svd(Q,compute_uv=False)[0]
    lam=np.linalg.norm(Q,axis=1)/w         # 線分ごとの λ の感度（定数＝重み付き平均 0）
    return null,C,lam.max(),(lam*L).max()
if __name__=="__main__":
    r2=1/np.sqrt(2)
    def run(label,Ns,f):
        for N in Ns:
            h=1/N; M,cols,info=build(N,*f(h)); null,C,tr,imp=measure(M,cols,info,h)
            print(f"{label} N={N}: cols {M.shape[1]} null {null}  C {C:.3g}  traction·h {tr*h:.3g}  impulse {imp:.3g}",flush=True)
    Ns=(8,16,32)
    run("control: no interface (width=period)",Ns,lambda h:((0,1),0.0,0.5,0.5))
    for c in (0.0,0.13,0.5):
        run(f"(a) 45deg c={c}h",Ns,lambda h:((-1,1),c*h,0.5,1.0))
    for eps in (0.5,0.1,0.01,0.001):
        run(f"(c) grid strip eps={eps} mid-cell",Ns,lambda h:((0,1),0.25+0.3*h,eps*h,1.0))
    for eps in (0.1,0.01,0.001):
        run(f"(c') grid strip eps={eps} across face",Ns,lambda h:((0,1),0.25-0.3*eps*h,eps*h,1.0))
        run(f"(b) 45deg strip eps={eps}",Ns,lambda h:((-1,1),0.13*h,eps*h,1.0))
        run(f"(b') slope-1/2 strip eps={eps}",Ns,lambda h:((-1,2),0.13*h,eps*h,1.0))
    # 45° の零の向きの閉じた形の当て（a=(1−c)h の角の三角の切れ端の線分に −b、b=ch の側に +a）
    for N in (8,16,33):
        h=1/N;c=0.13;a=(1-c)*h;b=c*h
        M,cols,info=build(N,(-1,1),c*h,0.5,1.0)
        z=np.zeros(M.shape[1])
        for key,k in cols.items():
            L,kind=info[k]
            if key[0]=='a' and key[3]==0: z[k]=-b if abs(L-np.sqrt(2)*a)<1e-9 else (a if abs(L-np.sqrt(2)*b)<1e-9 else 0)
            if key[0]=='f':
                # 界面 0 が切る面の線分だけ（両端の一方が界面の上）
                _,ax,fi,fj,ph,mid=key; m=mid/1e7
                px,py=((fi+1)*h,(fj+m)*h) if ax==0 else ((fi+m)*h,(fj+1)*h)
                ends=[(px,py-L/2),(px,py+L/2)] if ax==0 else [(px-L/2,py),(px+L/2,py)]
                on=any(abs((y-x-c*h+0.5)%1-0.5)<1e-9 for x,y in ends)
                if on and L<h-1e-9: z[k]=-b if abs(L-a)<1e-9 else (a if abs(L-b)<1e-9 else 0)
        print(f"45deg closed-form mode N={N}: |Mz|/|z| {np.linalg.norm(M@z)/np.linalg.norm(z):.1e}  nonzeros {int((z!=0).sum())}")
    geos=[("45 c=.13",lambda h:((-1,1),.13*h,.5,1.0)),("45 c=.5",lambda h:((-1,1),.5*h,.5,1.0)),("grid eps=1e-3",lambda h:((0,1),.25+.3*h,1e-3*h,1.0)),
          ("grid half",lambda h:((0,1),.25+.3*h,.5,1.0)),("45 strip 1e-3",lambda h:((-1,1),.13*h,1e-3*h,1.0)),("slope1/2 1e-2",lambda h:((-1,2),.13*h,1e-2*h,1.0)),
          ("slope1/3",lambda h:((-1,3),.13*h,.5,1.0)),("slope2/3",lambda h:((-2,3),.13*h,.5,1.0)),("slope -1",lambda h:((1,1),.13*h,.5,1.0))]
    for ex in (('S2',),('D',),('R',)):
        for label,f in geos:
            out=[]
            for N in (8,16,32):
                M,cols,info=build(N,*f(1/N),extra=ex); null,C,tr,imp=measure(M,cols,info,1/N); out.append(f"N={N} null {null} C {C:.3g} imp {imp:.3g}")
            print(f"S1+{ex[0]} {label}: "+" | ".join(out),flush=True)
