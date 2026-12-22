"""研究 #482 B 7947283224・7970751955：切れた小片（セル ∩ 相）に P0＋歪みを置いた時の、面と弧の力積の零の次元と最小の特異値（C、紙の問いの確かめ）。周期の箱と円。"""
import numpy as np
GX,GW=np.polynomial.legendre.leggauss(8)
def gq(a,b): return a+(GX+1)*(b-a)/2, GW*(b-a)/2
def build(N,R,cx,cy,modes,tang=True):
    h=1.0/N
    def phase(x,y): return 0 if (x-cx)**2+(y-cy)**2<R*R else 1
    def segments(p0,p1):
        p0=np.array(p0);p1=np.array(p1);d=p1-p0;f=p0-np.array([cx,cy])
        A=d@d;B=2*f@d;C=f@f-R*R;disc=B*B-4*A*C;ts=[0.0,1.0]
        if disc>0:
            for t in ((-B-np.sqrt(disc))/(2*A),(-B+np.sqrt(disc))/(2*A)):
                if 0<t<1: ts.append(t)
        ts.sort();out={}
        for a,b in zip(ts[:-1],ts[1:]):
            m=p0+d*(a+b)/2; ph=phase(*m); t,w=gq(a,b)
            out.setdefault(ph,[]).append((p0[0]+d[0]*t,p0[1]+d[1]*t,w*h))
        return {ph:tuple(np.concatenate([s[k] for s in v]) for k in range(3)) for ph,v in out.items()}
    faces={}
    for i in range(N):
        for j in range(N):
            faces[('x',i,j)]=segments(((i+1)*h,j*h),((i+1)*h,(j+1)*h))
            faces[('y',i,j)]=segments((i*h,(j+1)*h),((i+1)*h,(j+1)*h))
    br=[0.0,2*np.pi]
    for i in range(N+1):
        s=(i*h-cx)/R
        if abs(s)<1: a=np.arccos(s); br+=[a,2*np.pi-a]
        s=(i*h-cy)/R
        if abs(s)<1: a=np.arcsin(s)%(2*np.pi); br+=[a,(np.pi-np.arcsin(s))%(2*np.pi)]
    br=np.unique(br); arcs={}
    for a,b in zip(br[:-1],br[1:]):
        if b-a<1e-14: continue
        t,w=gq(a,b); x=cx+R*np.cos(t); y=cy+R*np.sin(t)
        key=(int(np.floor((cx+R*np.cos((a+b)/2))/h)),int(np.floor((cy+R*np.sin((a+b)/2))/h)))
        arcs.setdefault(key,[]).append((x,y,np.cos(t),np.sin(t),w*R))
    arcs={k:tuple(np.concatenate([s[m] for s in v]) for m in range(5)) for k,v in arcs.items()}
    cols={}; col=lambda k: cols.setdefault(k,len(cols))
    rows=[];scale=[]
    for i in range(N):
        for j in range(N):
            arc=arcs.get((i,j))
            sides=[(('x',i,j),1,(1,0),0,0),(('x',(i-1)%N,j),-1,(1,0),-1 if i==0 else 0,0),(('y',i,j),1,(0,1),0,0),(('y',i,(j-1)%N),-1,(0,1),0,-1 if j==0 else 0)]
            for ph in (0,1):
                M=64;t=(np.arange(M)+0.5)/M
                X,Y=np.meshgrid(i*h+t*h,j*h+t*h,indexing='ij'); m=((X-cx)**2+(Y-cy)**2<R*R)==(ph==0)
                present=any(ph in faces[k] for k,*_ in sides) 
                if not present: continue
                xc,yc=(X[m].mean(),Y[m].mean()) if m.any() else ((i+.5)*h,(j+.5)*h)
                area=max(m.sum()/M**2,1/M**2)*h*h
                tests=[lambda x,y:(np.ones_like(x),0*x), lambda x,y:(0*x,np.ones_like(x))]
                if 'S1' in modes: tests.append(lambda x,y:((x-xc),-(y-yc)))
                if 'S2' in modes: tests.append(lambda x,y:((y-yc),(x-xc)))
                for tn,v in enumerate(tests):
                    row={}
                    for key,sgn,n,px,py in sides:
                        s=faces[key]
                        if ph not in s: continue
                        xs,ys,w=s[ph]; vx,vy=v(xs+px,ys+py)
                        c=col((key,ph)); row[c]=row.get(c,0)+sgn*np.sum((vx*n[0]+vy*n[1])*w)
                    if arc is not None:
                        ax,ay,nx,ny,w=arc; o=1 if ph==0 else -1; vx,vy=v(ax,ay)
                        c=col(('an',i,j)); row[c]=row.get(c,0)+o*np.sum((vx*nx+vy*ny)*w)
                        if tang:
                            c=col(('at',i,j)); row[c]=row.get(c,0)+o*np.sum((-vx*ny+vy*nx)*w)
                    rows.append(row);scale.append(area*(1 if tn<2 else h*h))
    A=np.zeros((len(rows),len(cols)))
    for r,row in enumerate(rows):
        for c,val in row.items(): A[r,c]=val/np.sqrt(scale[r])
    return A,cols
def report(label,A):
    nrm=np.linalg.norm(A,axis=0); nrm[nrm==0]=1
    s=np.linalg.svd(A/nrm,compute_uv=False)
    null=A.shape[1]-int((s>1e-11*s[0]).sum())
    print(label,"null",null,"smin %.1e"%(s[s>1e-11*s[0]].min()))
for R,cx,cy in ((0.25,0.5031,0.4977),(0.3,0.52,0.47),(0.25,0.5,0.5),(0.27,0.513,0.491)):
    for N in (8,16,24,32):
        line=f"R={R} c=({cx},{cy}) N={N}:"
        for modes,t in (("S1",False),("S1",True),("S1S2",True),("",False)):
            A,_=build(N,R,cx,cy,modes,tang=t)
            nrm=np.linalg.norm(A,axis=0); nrm[nrm==0]=1
            s=np.linalg.svd(A/nrm,compute_uv=False); k=int((s>1e-11*s[0]).sum())
            line+=f" | [{modes or 'P0'}{'+t' if t else ''}] null {A.shape[1]-k} smin {s[k-1]:.1e}"
        print(line,flush=True)
