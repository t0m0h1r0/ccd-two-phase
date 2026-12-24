from h import *
PL={p[0]:p for p in places()}; _,ph,ct,d=PL['in r=20 45 normal']
s=Sp(ph);x=XT(s,0);s2=SpQ(ph);x2=XTq(s2,0); e=(0,16,16)
a=dict(x.tie(e)); b={k:float(v.p)/float(v.q) for k,v in x2.tie(e)}
def div(t):
    r={}
    for k,v in t.items():
        for p,sg in zip(ends(k),(-1,1)): r[p]=r.get(p,0)+sg*v
    return r
bd=div({e:1.}); rhs={}
for p,c in bd.items():
    for n,w in ([(p,1.)] if s.inner(p) else s.tie(p)): rhs[n]=rhs.get(n,0)+c*w
for t in (a,b):
    r=div(t); print('nodes',max(abs(r.get(k,0)-rhs.get(k,0)) for k in set(r)|set(rhs)))
    for (i,j) in ((0,0),(1,0),(0,1),(3,2),(5,4)):
        print((i,j),[sum(v*(k[1]+(.5 if k[0] else 0)-14)**i*(k[2]+(0 if k[0] else .5)-14)**j for k,v in t.items() if k[0]==o)-((e[1]-14)**i*(e[2]+.5-14)**j if o==0 else 0) for o in (0,1)])
print(b); print(sorted(a.items())[:12])
