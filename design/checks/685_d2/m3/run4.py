import sup4
sup4.WALL0=1
for N in (6,8,12,16,20):
    a=sup4.sup((N,.51,.487,.27),1);print('N',N,'S1* %.3f S2* %.3f 整合 %.0e'%a,flush=True)
b=[sup4.sup((N,.51,.487,.27),0)[:2] for N in (6,8,12,16)];print('対照',['%.2f %.2f'%x for x in b])
for eps in (1e-1,1e-3,1e-5):
    g=[z for z in (sup4.sup((8,.5,.5,k/8+sg*eps/8),1) for k in (2,3) for sg in (1,-1)) if z];print('先端 eps %g'%eps,len(g),['%.3f %.3f'%tuple(max(z[i] for z in g) for i in (0,1))],flush=True)
