from fractions import Fraction as F
for N in(32,64,128):
  h=F(1,N);R2=F(1,16);w=1;R2p=R2*(1+(h*h*w/2)**2)
  for nm,cx,cy in(('格子点',F(1,2),F(1,2)),('半セル,0',F(1,2)+h/2,F(1,2)),('.1h,.1h',F(1,2)+h/10,F(1,2)+h/10),('.1h,0',F(1,2)+h/10,F(1,2))):
    c=k=0
    def near(a,b,x): return max(a-x,x-b,0)
    def far(a,b,x): return max(abs(a-x),abs(b-x))
    for i in range(N):
      for j in range(N):
        d=(i*h-cx)**2+(j*h-cy)**2
        c+=(d<R2)!=(d<R2p)
        n=near(i*h,i*h+h,cx)**2+near(j*h,j*h+h,cy)**2;f=far(i*h,i*h+h,cx)**2+far(j*h,j*h+h,cy)**2
        ty=lambda r:(n<r,f>r)
        k+=ty(R2)!=ty(R2p)
    print(N,nm,'角',c,'セルの種類',k)
