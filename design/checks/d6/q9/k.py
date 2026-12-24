import re,sys
pats=sys.argv[2:]; w=int(sys.argv[1])
T={n:open(n+'.md').read() for n in('186','187')}
for p in pats:
    print('===',p)
    for n,t in T.items():
        ms=list(re.finditer(p,t))
        for m in ms[:12]:
            ln=t.count('\n',0,m.start())+1
            print(f' {n}:{ln}: '+t[max(0,m.start()-w):m.end()+w].replace('\n','⏎'))
        if len(ms)>12: print('  ...',n,len(ms))
