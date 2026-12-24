import json,math
V=json.load(open('valv.json')); NS=(24,36,48,72); print(len(V))
g=lambda v,r,q: float(v[r][q])
W=max(V,key=lambda s:float(V[s]['theta'])); print('max theta',W,V[W]['theta'],V[W]['worst']); W=max(V,key=lambda s:float(V[s]['theta0'])); print('max theta0',W,V[W]['theta0'])
P=lambda kind,N,ys,nm:next((V[s] for s in V if s.startswith('%s N=%d ys=.%d '%(kind,N,ys)) and s.split(') ',1)[1].endswith(nm)),None)
nms=[]; 
for s in V:
    n=s[s.index(') ')+2:]; nms+= [n] if n not in nms else []
for nm in nms:
    fl={N:P('flat',N,75,nm) for N in (24,72)}
    for kind,yss in (('vortex',(60,70,75,80,90) if nm==nms[0] else (75,)),('fold1',(75,)),('theta',(75,))):
        for ys in yss:
            R=[P('vortex' if (kind=='fold1' and N==24) else kind,N,ys,nm) for N in NS]
            if None in R: continue
            print('==',nm,kind,ys,'Sth',' '.join('%.1e'%float(v['theta']) for v in R),'| Sth0',' '.join('%.1e'%float(v['theta0']) for v in R),'| C2 %.0e'%float(R[0]['C2']))
            for r in ('inner','band','vertex'):
                for q in ('mu','s','eps'):
                    x=[g(v,r,q) for v in R]; f=max(g(fl[N],r,q) for N in fl)
                    if max(x)==0: continue
                    sl=[('%.1f'%(math.log(a/b)/math.log(N2/N1)) if min(a,b)>=10*f else '-') for a,b,N1,N2 in zip(x,x[1:],NS,NS[1:])]
                    print('  %-6s %-3s'%(r,q),' '.join('%.1e'%a for a in x),'floor %.1e'%f,sl)
