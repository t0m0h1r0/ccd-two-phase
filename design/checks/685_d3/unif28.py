import numpy as np
R=.25; rng=np.random.default_rng(28)
def Q(N,V,c,C0):
    h=1/N; tau=h*h/2; dl=C0*h**4; L=R+np.linalg.norm(V)+3*h; a=np.arange(np.floor((min(c[0],c[0]+V[0])-R)/h)-2,np.ceil((max(c[0],c[0]+V[0])+R)/h)+3); b=np.arange(np.floor((min(c[1],c[1]+V[1])-R)/h)-2,np.ceil((max(c[1],c[1]+V[1])+R)/h)+3)
    X,Y=np.meshgrid(a*h,b*h,indexing='ij'); px=X.ravel()-c[0]; py=Y.ravel()-c[1]; v2=V@V
    if v2==0: d=np.hypot(px,py)-R; return h*h*(np.abs(d)<=dl).sum()/tau
    m=(px*V[0]+py*V[1])/v2; q=px*px+py*py-m*m*v2
    def cross(r):                                                      # |p-c-Vt| < r の時刻の区間
        s=(r*r-q)/v2; o=s>0; w=np.sqrt(np.where(o,s,0)); return m-w,m+w,o
    clip=lambda x:np.clip(x,0,1); a1,b1,o1=cross(R+dl); a2,b2,o2=cross(R-dl); len1=np.where(o1,clip(b1)-clip(a1),0); len2=np.where(o2,clip(b2)-clip(a2),0); dw=len1-len2
    a0,b0,o0=cross(R); Z=(o0&(a0>0)&(a0<1)).sum()+(o0&(b0>0)&(b0<1)).sum(); vis=(dw>0).sum()
    return h*h*(dw.sum()/tau+vis+Z)
for C0 in (1,100):
    print('C0',C0)
    for N in (24,48,96,192):
        h=1/N; o=[]
        for s in (1.,.3,.1,.03,'e'):
            sp=np.sqrt(C0)*h if s=='e' else s
            if sp<np.sqrt(C0)*h*(1-1e-9): o.append('   -  '); continue
            w=0
            for D in ((1,1),(1,2),(2,3)):
                e=np.array(D)/np.hypot(*D); n=np.array([-e[1],e[0]]); C=[rng.uniform(0,h,2) for _ in range(20)]+[-R*n,-R*n+n*h**4*C0*.99,-R*n-n*h**4*C0*.99,-R*n-e*sp/2,np.zeros(2)]
                w=max(w,max(Q(N,sp*e,c,C0) for c in C))
            o.append('%.3f'%w)
        print(N,'|V|=1,.3,.1,.03,sqrt(C0)h:',o,'V=0 中心が角 %.2f'%Q(N,np.zeros(2),np.zeros(2),C0),flush=True)
