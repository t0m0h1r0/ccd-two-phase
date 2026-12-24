# 手の例の数え直し：外の相、円の頂点が x=eps、中心 y=.5。K'=(-1,-3)、風上 (-1,-2)
import numpy as np
LAM=[1,63,321,1023]
def go(r,eps):
    cx=eps-r;cy=.5
    full=lambda a,b:np.hypot(max(a-cx,cx-a-1,0),max(b-cy,cy-b-1,0))>=r
    act=lambda a,b:max(np.hypot(p-cx,q-cy) for p in(a,a+1) for q in(b,b+1))>r
    F=lambda i,j:{(a,b) for a in range(i-3,i+3) for b in range(j-3,j+3) if full(a,b)}
    d=lambda j,l:max(l-j,j-l-5,0)
    def tie(i,j):
        if F(i,j):return {(i,j)}
        B=min((LAM[d(i,x)]*LAM[d(j,y)],d(i,x)+d(j,y),x,y) for x in range(i-8,i+4) for y in range(j-8,j+4)
          if d(i,x)<4 and d(j,y)<4 and all(F(x+p,y+q) for p in range(6) for q in range(6)))
        return {(B[2]+p,B[3]+q) for p in range(6) for q in range(6)}
    rd=lambda a,b:set().union(*(tie(i,j) for i in range(a-2,a+4) for j in range(b-2,b+4)))
    P=lambda c:set().union(*(F(*n) for n in rd(*c)))
    K,U=(-1,-3),(-1,-2);p=P(K);bad=[n for n in rd(*U) if not F(*n)&p]
    print(r,eps,'cut col0',[b for b in range(-6,8) if not full(0,b)],'K act/full',act(*K),full(*K),'U',act(*U),full(*U),'F(-2,1)',F(-2,1),'missing free nodes',sorted(bad),'after fix',[n for n in rd(*U) if not F(*n)&(p|P(U))])
for r,e in((6,.3),(20,.1)):go(r,e)
