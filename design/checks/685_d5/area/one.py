# 乱数の検査：z は Z に入らない場。新旧の点で同じ場 z を読む。見込み：3 つの等式の残り <=1e-12、対照（面積の合わない M_p=旧重み）で外れる
import numpy as np
g=np.random.default_rng(3); w=[0,0,0,0,0]
for t in range(300):
    no,nn,P,k=40,45,6,7; mo=g.uniform(.1,1,no); mn=g.uniform(.1,1,nn); mn*=mo.sum()/mn.sum()
    so=g.dirichlet(np.ones(P),no).T; sn=g.dirichlet(np.ones(P),nn).T; zo,zn=g.normal(size=(no,2)),g.normal(size=(nn,2))
    dm=so@mo-sn@mn; M=sn@mn; zb=(sn*mn)@zn/M[:,None]; f=(dm[:,None]-dm[None])/P     # antisymmetric, row sum = dm (sum dm=0)
    br=(so*mo)@zo-(sn*mn)@zn; G=br-.5*(f[:,:,None]*(zb[:,None]+zb[None])).sum(1); c=sn.T@(G/M[:,None])
    Z=g.normal(size=(nn,2,k)); Z[:,:,0]=[1,0]; Z[:,:,1]=[0,1]; B=Z.reshape(2*nn,k); D=np.repeat(mn,2); q=(zn+c).ravel(); y=(B @ np.linalg.solve(B.T @ (D[:,None]*B),B.T @ (D*q))).reshape(nn,2)
    E=lambda m,v:.5*(m[:,None]*v*v).sum()
    w[0]=max(w[0],abs(mn@y-mo@zo).max())
    v=lambda s,m,z:.5*sum((s[p]*m)@((z-zb[p])**2).sum(1) for p in range(P))
    rhs=-(v(so,mo,zo)-v(sn,mn,zn))+E(mn,c)-E(mn,zn+c-y); w[1]=max(w[1],abs(E(mn,y)-E(mo,zo)-rhs))
    U=np.array([1.3,-.4]); br=dm[:,None]*U; w[2]=max(w[2],abs(br-.5*(f[:,:,None]*2*U).sum(1)).max())
    w[3]=max(w[3],abs(E(mn,y)-E(mo,zo)-(rhs+E(mn,zn+c-y))).max())
print('momentum %.1e energy %.1e uniform g %.1e | control without projection loss %.1e'%tuple(w[:4]))
