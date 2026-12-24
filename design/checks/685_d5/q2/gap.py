# D2 8018013692 rule (3): both outer halves have foot > arc while the cap is the main piece?
import math
def A(p): return abs(sum(p[i][0]*p[i-1][1]-p[i-1][0]*p[i][1] for i in range(len(p))))/2
n=0;ex=None
for R in (2,3,5,10):
  for i in range(1,100):
    for j in range(1,100):
      x,t=i/100,j/100
      yl=t-(R-math.sqrt(R*R-x*x)); yr=t-(R-math.sqrt(R*R-(1-x)**2))
      if yl<=0 or yr<=0: continue
      cap=A([(0,0),(1,0),(1,yr),(x,t),(0,yl)]); l=A([(0,yl),(x,t),(x,1),(0,1)]); r=A([(x,t),(1,yr),(1,1),(x,1)])
      if cap>max(l,r) and 1-t>math.hypot(x,t-yl) and 1-t>math.hypot(1-x,t-yr):
        n+=1; ex=ex or (R,x,t,round(cap,3),round(l,3),round(r,3),1-t,round(math.hypot(x,t-yl),3),round(math.hypot(1-x,t-yr),3))
print(n,ex)
