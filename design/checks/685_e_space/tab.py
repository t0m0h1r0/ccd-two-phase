import json, math
V={(N,s):json.load(open('v/n%d_%s.json'%(N,s))) for N in (36,48,60) for s in ('0','p','m')}
FIELDS = dict(M1=[('L', 'inner'), ('H', 'inner')], M2=[(p, r) for p in ('all', 'L', 'H') for r in ('near', 'whole')])
for name,line in (('M1',3.8),('M2',1.8)):
    rows=[]; bad=[]
    for p,reg in FIELDS[name]:
        for nm in ('l2','max'):
            sl1=[];sl2=[]
            for j in '123':
                for s in '0pm':
                    e=[V[N,s][j][p][reg][nm] for N in (36,48,60)]; a=math.log(e[0]/e[1])/math.log(4/3); b=math.log(e[1]/e[2])/math.log(1.25); sl1.append(a); sl2.append(b)
                    if min(a,b)<line: bad.append((p,reg,nm,j,s,round(a,2),round(b,2)))
            rows.append((p,reg,nm,min(sl1),max(sl1),min(sl2),max(sl2)))
    print(name,'line',line,'below',len(bad),'of',len(FIELDS[name])*2*9)
    for r in rows: print('  %-3s %-5s %-3s | 36-48 %.2f..%.2f | 48-60 %.2f..%.2f'%r)
    for b in bad[:40]: print('   bad',b)
for p in ('L','H'):
    print(p,'l2 center T whole',' '.join('%.3e'%V[N,'0']['3'][p]['whole']['l2'] for N in (36,48,60)),'| inner',' '.join('%.3e'%V[N,'0']['3'][p]['inner']['l2'] for N in (36,48,60)))
