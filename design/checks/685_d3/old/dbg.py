from o2 import *
nm,ph,ct,d=[p for p in places() if p[0]=='in r=6 vertex tangential'][0]
D=.075;c=(2*np.pi/24)**2; print(nm,ph.c,ph.r,ct,d)
for K in [(0,-2),(0,-1),(0,0),(0,1),(0,3)]+[(-1,-1),(1,-1)]:
    xm,ym=K[0]+.5-ph.c[0],K[1]+.5-ph.c[1];sw=abs(xm)>abs(ym)
    r=rules(ph,K,D,d,c); print(K,ph.full(*K),'sw',sw,'area-1 %.2e %.2e'%(r[0][2].sum()-1,r[1][2].sum()-1),len(r[0][2]))
    p=swap(ph) if sw else ph;k=(K[1],K[0]) if sw else K;e=(d[1],d[0]) if sw else d;tr=Gen(D,e[0],e[1],c)
    R=p.r;X0,Y0=p.c;br=[]
    for q in (k[1]-1,k[1],k[1]+1):
        for sg in(-1,1):
            qq=R*R-(q-Y0)**2;x=X0+sg*max(qq,0)**.5;br.append(round(float(x),3))
    # columnwise strip lengths
    xs=np.linspace(k[0]+.01,k[0]+.99,5)
    print('   e',e,'curves-off',[np.round([(tr.fwd(x,q)-q)*1e4 for x in xs],2).tolist() for q in (k[1]-1,k[1],k[1]+1)])
    # area by independent dense rule: strips by x with total length
    X,Y,Wt=r[0]; print('   x-hist',np.round(np.histogram(X,bins=4,range=(k[0],k[0]+1) if not sw else (K[0],K[0]+1),weights=Wt)[0]-.25,6))
