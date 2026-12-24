exec(open('diag.py').read().split("rng=")[0])
rng=np.random.default_rng(4)
for N in (8,16):
    h=1/N;o=[];n=0
    while len(o)<60 and n<600:
        n+=1;c=.45+.1*rng.random(2);R=.2+.1*rng.random();g=[(x*N)%1 for x in (c[0]+R,c[0]-R,c[1]+R,c[1]-R)]
        if min(min(x,1-x) for x in g)<.02: continue
        q=P(N,*c,R,1)
        if not q: continue
        m,J,vel,ar,s,M=ns['LAST']
        sp=np.hypot(*vel.T);t=int(sp.argmax());A=[x[2]/h**2 for x in m.tri]
        al=[np.linalg.norm(m.X[list(e)[0]]-m.X[list(e)[1]])/h for e in m.arcs]
        o.append((q[1]/R,sp[t],A[t],min(A),min(al),min(ar)/h**2,len(m.arcs)))
    o=np.array(o);i=np.argsort(-o[:,0])
    print('N',N,'列: H/R, 最大の速さ, その扇の面積/h2, 最小の扇の面積/h2, 最短の弧/h, 最小の小片/h2, 弧の数')
    for r in o[i[:10]]: print(' '.join('%.3g'%x for x in r))
    print('中ほど');[print(' '.join('%.3g'%x for x in r)) for r in o[i[28:32]]]
    L=np.log(o);print('H/R との log の相関: 最小の扇 %.2f 最短の弧 %.2f 最小の小片 %.2f'%tuple(np.corrcoef(L[:,0],L[:,j])[0,1] for j in (3,4,5)))
