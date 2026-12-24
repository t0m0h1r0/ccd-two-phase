from tile import *; import o3,time
ph=[p for p in o3.places() if p[0]=='in r=20 vertex tangential'][0][1]
D=.075;k=2*np.pi/24;ve=Vel(1.,1.,k,2.5,19.75,k*k)
# derivatives, area preservation of the map
x=np.array([1.3]);y=np.array([18.7]);e=1e-6;b=ve(x,y);f=lambda i,dx,dy:(ve(x+dx,y+dy)[i]-ve(x-dx,y-dy)[i])/2/e
print('deriv',[float(abs(p-q)[0]) for p,q in ((b[2],f(0,e,0)),(b[3],f(0,0,e)),(b[4],f(1,e,0)),(b[5],f(1,0,e)))])
for K,n in (((0,10),12),((2,19),24),((3,19),24),((1,20),24)):
    ar=1. if ph.full(*K) else ph.pts(*K,0.)[2].sum()
    for sd in ('new','old'):
        t=time.time(); T=Tile(ph,K,D,ve,sd,not ph.full(*K)); r=T.rule(n); z=time.time()-t
        print(K,sd,'pts',len(r[0]),'area %.1e'%(r[2].sum()-ar),'neg %.0e'%min(0,r[2].min()),'range',np.round([r[0].min()-K[0],r[0].max()-K[0],r[1].min()-K[1],r[1].max()-K[1]],3),'%.2fs'%z,flush=True)
