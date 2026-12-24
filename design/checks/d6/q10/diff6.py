from fractions import Fraction as F
import random
def solve(A,b):
    n=len(A);M=[r[:]+[x] for r,x in zip(A,b)]
    for i in range(n):
        p=next(k for k in range(i,n) if M[k][i]!=0);M[i],M[p]=M[p],M[i]
        M[i]=[x/M[i][i] for x in M[i]]
        for k in range(n):
            if k!=i and M[k][i]!=0: M[k]=[x-M[k][i]*y for x,y in zip(M[k],M[i])]
    return [r[-1] for r in M]
fact=[1,1,2,6,24,120]
def der(p,k,x):
    s=F(0)
    for n in range(k,6):
        c=1
        for q in range(k): c*=n-q
        s+=p[n]*c*x**(n-k)
    return s
def hermite(j0,j1):
    A=[];b=[]
    for x,j in((F(0),j0),(F(1),j1)):
        for k in range(3):
            A.append([der([F(int(i==n)) for i in range(6)],k,x) for n in range(6)]);b.append(j[k])
    return solve(A,b)
def pieces(bb):
    a=1-bb
    v={0:F(24,45),1:F(10,45),2:F(1,90)}
    # w''=-(1-c)(11c+19)/15 = -(19-8c-11c^2)/15 ; c^2=(1+cos2)/2
    s={0:-(F(19)-F(11,2))/15,1:F(4,15),2:F(11,60)}
    # w' symbol i sin(a+bc): sum_j d_j e^{-ij t}; at node 0 of field sum c_i phi(-i): phi'(-1)=a/2, phi'(-2)=b/4
    d={0:F(0),1:-a/2,2:-bb/4}
    J=lambda n:(F(0),)*3 if abs(n)>=3 else (v[abs(n)],d[abs(n)]*(1 if n>0 else -1),s[abs(n)])
    return [hermite(J(n),J(n+1)) for n in range(-3,3)]
Z=[F(0)]*6
def jump(P,k):
    return [der(P[n] if n<6 else Z,k,F(0))-der(P[n-1] if n>0 else Z,k,F(1)) for n in range(7)]
b6=[1,-6,15,-20,15,-6,1]
j0=jump(pieces(F(0)),3);j1=jump(pieces(F(1)),3)
bb=(F(1,60)-j0[0])/(j1[0]-j0[0]);P=pieces(bb)
print('b=',bb,'T0',jump(P,3)==[F(x,60) for x in b6],'jets C2',all(x==0 for k in range(3) for x in jump(P,k)))
J5=jump(P,5);print('P1 [4]=0',all(x==0 for x in jump(P,4)),'[5]/D6',set(x/y for x,y in zip(J5,b6)))
print('sum=1',[sum(p[n] for p in P) for n in range(6)]==[1,0,0,0,0,0])
# chi: phi'(x)=chi(x+1/2..)-shift: chi pieces on 5 cells, cumulative
D=[[p[n+1]*(n+1) for n in range(5)]+[F(0)] for p in P]
X=[];acc=Z[:]
for p in D: acc=[x+y for x,y in zip(acc,p)];X.append(acc)
print('chi support 5:',all(x==0 for x in X[5])); X=X[:5]
def integ(p,x0,x1): return sum(p[n]*(x1**(n+1)-x0**(n+1))/(n+1) for n in range(6))
random.seed(3)
def test(Q,r,gam3):
    w=len(Q);bn=[1]
    for _ in range(r): bn=[x-y for x,y in zip([0]+bn,bn+[0])]
    bn=[-x for x in bn] if bn[0]<0 else bn
    jj=[jump_g(Q,k) for k in range(6)]
    cf=[jj[k][0]/bn[0] for k in range(6)]
    assert all(jj[k][n]==cf[k]*bn[n] for k in range(6) for n in range(w+1))
    gs=set()
    for dl in (F(1,500),F(1,100)):
        g=sum(cf[k]*dl**(k+1)/(fact[k]*(k+1)) for k in range(6))
        for eta in (F(1,10**6),F(1,3),F(999,1000)):
            Nc=20;c=[F(random.randint(-99,99),7) for _ in range(Nc+w+2)]
            cell=lambda j:[sum(c[j-n+w]*Q[n][m] for n in range(w)) for m in range(6)]
            # phase (new) = (1-eta, Nc-1+eta2); cells 0..Nc-1, end cells cut
            L=1-eta;R=Nc-1+F(1,2)
            old=new=F(0)
            for j in range(Nc):
                lo,hi=max(L,F(j)),min(R,F(j+1)); new+=integ(cell(j),lo-j,hi-j)
                lo,hi=max(L,j+dl),min(R,j+1+dl)
                if j==0: lo=L
                old+=integ(cell(j),lo-j,hi-j) if hi>lo else 0
            if L>=1+0: pass
            nodes=[n for n in range(1,Nc) if L<n<R]
            dif=lambda n:sum(bn[m]*c[n-m+w] for m in range(w+1))
            pred=-g*sum(dif(n) for n in nodes)
            # telescoped
            b1=[1]
            for _ in range(r-1): b1=[x-y for x,y in zip([0]+b1,b1+[0])]
            b1=[-x for x in b1] if b1[0]<0 else b1
            d1=lambda n:sum(b1[m]*c[n-m+w] for m in range(w))
            tel=-g*(d1(nodes[-1])-d1(nodes[0]-1))
            print(r,'dl',dl,'eta',eta,'diff',old-new-pred,'telesc',pred-tel,'size',float(old-new))
        print('  g/lead',float(g/gam3(dl)))
def jump_g(Q,k):
    w=len(Q);return [der(Q[n] if n<w else Z,k,F(0))-der(Q[n-1] if n>0 else Z,k,F(1)) for n in range(w+1)]
test(P,6,lambda d:d**4/1440); test(X,5,lambda d:d**3/360)
