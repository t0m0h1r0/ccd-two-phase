import io,contextlib,numpy as np
exec(open('ang.py').read().split("if __name__")[0])
red,rows=prep((1,1))
for r in(2.346,2.357,2.387): 
    A,T=mats(.5/r,red,rows); print('r',r,'跡だけ',np.linalg.svd(A,compute_uv=False)[-1])
print('4.24?',np.linalg.norm(np.linalg.pinv(np.array([[-1,6,-15],[-6,35,-84.]])),2))
M=np.array([[-1,6,-15],[-6,35,-84.]]);print([np.linalg.norm(np.linalg.pinv(M/np.array([[a],[b]])),2) for a,b in((1,1),(np.linalg.norm([1,6,15,20,15,6]*1),np.linalg.norm([6,35,84,105,70,21])))])
# はみ出し用のセルを除いた節点（相の点が在るセルの 6x6）だけで数える
for e in((1,1),(-1,-1),(1,0),(-1,0),(0,-1),(2,1),(1,2),(3,1),(3,2),(4,3),(5,4),(5,2),(7,3),(-2,-1),(-3,-2)):
    base,ext,pad=cells(e,34); p,q=e; f=lambda x,y:-q*x+p*y
    real=set(c for c in pad if max(f(c[0]+a,c[1]+b) for a in(0,1) for b in(0,1))>0) | {(x-a,y-b) for c in ext.values() for (x,y) in c for a in(0,1) for b in(0,1)}
    N=nodes(real); o,_=types(e,34)
    allk={tuple(sorted(t[4].items())) for t in o}; k={tuple(sorted(t[4].items())) for t in o if t[1] in N}
    print(e,'全部',len(allk),'はみ出しを除く',len(k),sorted({t[0] for t in o if t[1] in N}))
