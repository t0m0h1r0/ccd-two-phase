import random
p=2**31-1
def mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%p
    return r
def pw(a,n):
    r=[1]
    for _ in range(n): r=mul(r,a)
    return r
def rank(M):
    M=[r[:] for r in M]; rk=0; n=len(M[0])
    for c in range(n):
        piv=next((i for i in range(rk,len(M)) if M[i][c]),None)
        if piv is None: continue
        M[rk],M[piv]=M[piv],M[rk]; inv=pow(M[rk][c],p-2,p)
        for i in range(len(M)):
            if i!=rk and M[i][c]:
                f=M[i][c]*inv%p; M[i]=[(x-f*y)%p for x,y in zip(M[i],M[rk])]
        rk+=1
    return rk
def kern(X,Y,k):
    dX=[(i*X[i])%p for i in range(1,len(X))]; dY=[(i*Y[i])%p for i in range(1,len(Y))]
    L=40; rows=[]
    for comp in (0,1):
        for a in range(k+1):
            for b in range(k+1-a):
                m=mul(pw(X,a),pw(Y,b))
                t=mul(m,dY) if comp==0 else [(-c)%p for c in mul(m,dX)]
                rows.append(t+[0]*(L-len(t)))
    return len(rows), len(rows)-rank(rows)
random.seed(1)
X=[random.randrange(p) for _ in range(6)]; Y=[random.randrange(p) for _ in range(6)]
print("quintic:",[(k,)+kern(X,Y,k) for k in range(6)])
# known answer: straight segment (kernel = all fields tangent to it)
print("line:",[(k,)+kern([1,2],[3,5],k) for k in range(3)])
