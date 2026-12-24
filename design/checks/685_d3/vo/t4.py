import sys; from v2 import *
import tile as T
ph,ct,v,D=one((PL[1][0],(1,1)),24,.75,'vortex'); K=(ct[0]+3,ct[1]); t=T.Tile(ph,K,D,v,'new',True)
P=list(t.pieces())
def on(p,n): t.pieces=lambda:iter([p]); return t.rule(n)
for p in P:
    a,b,c=[on(p,n) for n in (12,24,32)]
    g=lambda q:(leg(q[0]-K[0],6)[:,:,None]*leg(q[1]-K[1],6)[:,None,:]).reshape(len(q[0]),-1)
    G=[(g(q).T*q[2])@g(q) for q in (a,b,c)]
    print('%.1e %.1e area %.3e'%(np.abs(G[0]-G[2]).max(),np.abs(G[1]-G[2]).max(),c[2].sum()),p, 'ranges x %.6f %.6f y %.6f %.6f'%(c[0].min(),c[0].max(),c[1].min(),c[1].max()))
print('---'); p=P[7]
for n in (10,12,14,16,20,24,28,32,40): 
    t.pieces=lambda:iter([p]); T.PC[3]=0; q=t.rule(n); print(n,repr(q[2].sum()),(q[2]*q[0]**9).sum()/4**9,T.PC[3],T.PC[2])
xx=np.linspace(3,3.92,24); y=t.H(('m',19.),xx)[0]; X,Y=t.mid(xx,y); print(Y-19)
yy=np.linspace(18.96,19,8); x=t.V(('c',4.),yy)[0]; print(t.fwd(x,yy)[0]-4)
from numpy.polynomial import chebyshev as Ch
for h in (('m',19.),('c',19.)): z=np.cos(np.pi*(np.arange(40)+.5)/40); print(h,np.abs(Ch.chebfit(z,t.H(h,3.46+.46*z)[0],24))[6:])
print('+++'); z=np.cos(np.pi*(np.arange(40)+.5)/40)
for h in (('m',19.),('s',19.)):
    for q in (0,1): print(h,q,np.abs(Ch.chebfit(z,t.H(h,3.46+.46*z)[q],20))[8:].max())
for l in (('s',3.),('c',4.)):
    for q in (0,1): print(l,q,np.abs(Ch.chebfit(z,t.V(l,18.98+.0199*z)[q],20))[8:].max())
h=1e-5; print(np.abs((t.H(('m',19.),xx+h)[0]-t.H(('m',19.),xx-h)[0])/2/h-t.H(('m',19.),xx)[1]).max(), np.abs((t.V(('c',4.),yy-.001+h)[0]-t.V(('c',4.),yy-.001-h)[0])/2/h-t.V(('c',4.),yy-.001)[1]).max())
S=T.Tile(ph,K,D,v,'new',True); g=np.linspace(.02,.98,24); G=np.linspace(.02,.98,24)
print(np.abs(Ch.chebfit(z,t.H(('m',19.),3.46+.46*z)[1],20)))
