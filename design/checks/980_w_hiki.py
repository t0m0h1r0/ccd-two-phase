import cmath, math
s=-3.51323238+9.73412229j; T=.375
ans=lambda t:(cmath.exp(-1j*math.pi/4+s*t)).real
def a(M,j): tau=T/M; return (cmath.exp(-1j*math.pi/4)*((1+s*tau/2)/(1-s*tau/2))**(M*j//15)).real
r=lambda v: math.sqrt(sum(x*x for x in v)/len(v))
d=[r([a(M,j)-a(2*M,j) for j in range(1,16)]) for M in (60,120,240)]
print(d,d[0]/d[1],d[1]/d[2],'rms',r([ans(j/40) for j in range(1,16)]))
for x in (12.2857,72.1): print(x,(4*x-2)/(x+2),(16*x-2)/(4*x+2))
# 割れない時の例：F=1
D2,D3=20.,1.9; print('例', (D2-2)/(D3+2), D3-2)
print('符号', [round(ans(j/40),3) for j in range(16)])
