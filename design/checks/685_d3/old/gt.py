# 前の写像の則だけの道具の行：面積（折れ→点を増やすと収束）と、c=0 で並進の則に戻る事。μ・ε′ は出さない
import o2, numpy as np
ph=o2.Ph((.31,.17),20.,True); D=.075; c=(2*np.pi/24)**2
for K in ((3,2),(14,13),(14,14),(13,15)):
    if not ph.meets(*K): continue
    ar=1. if ph.full(*K) else ph.pts(*K,0.)[2].sum()
    f=lambda n,cc: o2.rule(ph,K,[K[0]+D],[K[1]-1,K[1],K[1]+1],None,n,o2.Gen(D,1,1,cc))
    a=f(24,1e-14); b=o2.rule(ph,K,[K[0]+D],[K[1]-1,K[1],K[1]+1],lambda x:D+0*x,24)
    print(K,'full' if ph.full(*K) else 'cut','c=0: area %.0e, points %.0e'%(a[2].sum()-ar,np.abs(np.sort(a[1])-np.sort(b[1])).max()),'kink converges:',['%.0e'%abs(f(n,c)[2].sum()-ar) for n in (96,192)])
