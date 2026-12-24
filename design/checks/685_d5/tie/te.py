import tie,numpy as np,time
p=2147483629; g=np.random.default_rng(0); A=g.integers(0,p,(300,40)); B=g.integers(0,p,(40,400)); M=tie.mm(A,B,p)
chk=[[sum(int(x)*int(y) for x,y in zip(A[i],B[:,j]))%p for j in range(3)] for i in range(3)]; print('mm',(M[:3,:3]==np.array(chk)).all()); print('rank40',tie.elim(M.copy(),p,400)[0])
M=g.integers(0,p,(1500,5000)); t=time.time(); print(tie.elim(M,p,5000)[0],time.time()-t)
s=tie.setup(4.3,.31,.17,'A'); print({k:list(s[0].values()).count(k) for k in 'FC'},len(s[2]))
