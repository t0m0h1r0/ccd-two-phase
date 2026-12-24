from fractions import Fraction as F
from math import factorial
def solve(A,b):
  n=len(A);M=[r[:]+[x] for r,x in zip(A,b)]
  for i in range(n):
    p=next(k for k in range(i,n) if M[k][i]);M[i],M[p]=M[p],M[i]
    d=M[i][i];M[i]=[x/d for x in M[i]]
    for k in range(n):
      if k!=i and M[k][i]: M[k]=[x-M[k][i]*y for x,y in zip(M[k],M[i])]
  return [r[-1] for r in M]
# hermite quintic on [0,1], data (f,f',f'')x2 -> monomials
rows=[]
for x in(0,1):
  for r in range(3):
    rows.append([F(factorial(j)//factorial(j-r)*(x**(j-r) if j>r or x else (1 if j==r else 0))) if j>=r else F(0) for j in range(6)])
def der(c,x,r): return sum(c[j]*(factorial(j)//factorial(j-r))*F(x)**(j-r) for j in range(r,6))
def jumps(v): # v: f,f',f'' at -1,0,1
  L=solve(rows,v[0:6]);R=solve(rows,v[3:9])
  return [der(R,0,r)-der(L,1,r) for r in(3,4,5)]
ok=ok2=True;bad=0;J=[];E=[]
for k in range(9):
  v=[F(int(i==k)) for i in range(9)]
  j3,j4,j5=jumps(v);fm,dm,sm,f,d,s,fp,dp,sp=v
  e1=d+F(7,16)*(dp+dm)-F(1,16)*(sp-sm)-F(15,16)*(fp-fm)
  e2=s-F(1,8)*(sp+sm)+F(9,8)*(dp-dm)-3*(fp-2*f+fm)
  ok&=j4==384*e1;ok2&=j3-j5/60==-16*e2;bad+=(j3-j5/50!=-16*e2)
print('恒等式1',ok,'恒等式2',ok2,'1/50で破れる本数',bad)
# Taylor/Fourier: symbols with theta. solve for f',f'' given f=e^{i th x}
import mpmath as mp
mp.mp.dps=60
def ccd(t):
  c,s=mp.cos(t),mp.sin(t)  # d=i D, s2=-S : d+7/16*2c d -1/16*2i s S2 =15/16*2 i s
  A=mp.matrix([[1+mp.mpf(7)/8*c,-mp.mpc(0,1)*s/8],[mp.mpf(9)/4*mp.mpc(0,1)*s,1-c/4]])
  b=mp.matrix([mp.mpf(15)/8*mp.mpc(0,1)*s,6*(c-1)]);return mp.lu_solve(A,b)
def quint(t):
  phi=lambda x:mp.sincpi(x/2/mp.pi)**6
  # B5 nodal values: 66/120,26/120,1/120
  f=(66+52*mp.cos(t)+2*mp.cos(2*t))/120
  d=mp.mpc(0,1)*(2*5*mp.sin(2*t)+2*50*mp.sin(t))/120
  s=(-120+2*20*mp.cos(t)+2*20*mp.cos(2*t))/120
  return d/f,s/f
for t in(mp.mpf('1e-4'),):
  x=ccd(t);q=quint(t)
  print('CCD f1 1/',mp.nstr(t**7/abs(x[0]-mp.mpc(0,t)),10),' f2 x75600:',mp.nstr(75600*(x[1]+t*t)/t**8,10))
  print('5次 f1 1/',mp.nstr(t**7/abs(q[0]-mp.mpc(0,t)),10),' f2 1/',mp.nstr(t**6/(q[1]+t*t),10))
# 1-cell gram
def poly_shift(a):
  # B6 cardinal on [-3,3]: sum (-1)^k C(6,k)(x+3-k)_+^5/120
  from math import comb
  out=[]
  for cell in range(-3,3): # x=cell+u
    c=[F(0)]*6
    for k in range(0,cell+4):
      s=F(cell+3-k)
      for j in range(6): c[j]+=F((-1)**k*comb(6,k)*comb(5,j),120)*s**(5-j)
    d2=[c[j+2]*(j+2)*(j+1) if j+2<6 else F(0) for j in range(6)]
    out.append([x+a*y for x,y in zip(c,d2)])
  return out
for nm,a in(('CCD',F(1,60)),('C4',F(0))):
  P=poly_shift(a);G=mp.matrix(6,6)
  for i in range(6):
    for j in range(6):
      g=sum(P[i][p]*P[j][q]/(p+q+1) for p in range(6) for q in range(6));G[i,j]=mp.mpf(g.numerator)/g.denominator
  ev=mp.eigsy(G,eigvals_only=True);print(nm,'1次元の1セルの固有値 最小/最大',mp.nstr(min(ev),5),mp.nstr(max(ev),5),'係数/L2 <=',mp.nstr(1/mp.sqrt(min(ev)),5))
