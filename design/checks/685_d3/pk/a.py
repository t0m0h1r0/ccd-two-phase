from t import *
# tools
big=Ph((.3,.2),40.,True); print('tool full',analyse(big,(0,0),2))
# reproduction: cubic psi
def psi(x,y): return x**3-2*x*x*y+y**3+x*y
def bc(j): # quintic B-spline coefs reproducing cubic: c = f - (1/4) lap f (var=1/2 per dir)
    x,y=j; return psi(x,y)-.25*((6*x-4*y)+6*y)
s=Sp(Ph((.3,.2),6.3,True)); e=0
for K in cuts(s.ph):
    for a in range(6):
        for b in range(6):
            j=(K[0]+a-2,K[1]+b-2)
            if not s.inner(j): e=max(e,abs(sum(w*bc(q) for q,w in s.tie(j))-bc(j))/(1+abs(bc(j))))
print('tool repro',e)
rng=np.random.default_rng(3)
print('geom: r, inn, notie frac(cells), max dist 3x3')
for inn in (True,False):
    for r in (1.0,1.2,1.42,1.6,2.0,2.5,2.84,3.5,5,8,20):
        nt=tot=0;mx=0;mxs=0
        for t in range(60 if r<8 else 15):
            ph=Ph(tuple(rng.random(2)),r,inn); s=Sp(ph)
            for K in cuts(ph):
                tot+=1; mx=max(mx,block(ph,K,3)); mxs=max(mxs,block(ph,K,1))
                if r<8: nt+=any((not s.inner((K[0]+a-2,K[1]+b-2))) and s.tie((K[0]+a-2,K[1]+b-2)) is None for a in range(6) for b in range(6))
        print(r,inn,nt,tot,'full1',mxs,'full3',mx,flush=True)
