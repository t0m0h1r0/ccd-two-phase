from bl import *
from math import gcd
from collections import Counter
bad=[]
for b in range(2,10):
  for a in range(1,b):
    if gcd(a,b)>1: continue
    o,inn,rows,F=model(a,b,2.4,.13,16,info=True); c=Counter(max(round(a*(p[0]-2)+b*(p[1]-2)) for p in q) for _,q in rows); want={a,b}|({2*a} if b<=2*a else set())
    want={a,b} if b>2*a else {a,b,2*a}
    if set(c)!=want: bad.append((a,b,dict(c)))
print('σ の型が g1〜g3 と違う向き',bad)
for s in(5**.5-2,2**.5-1,3**.5-1,.9271):
    o,inn,rows,F=model(s,1.,2.4,.13,16,single=True,info=True); print('角1つ 傾き%.3f'%s,'式',len(rows),o)
