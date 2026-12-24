from c10 import *
R=.2513
for N in (24,48,96):
    o=[]
    for a in (.1,.4,.8):
        for b in (.1,.4,.8):
            c=np.array([(round((.44+R)*N)+a)/N-R,(round(.44*N)+b)/N]);r=supall(N,c,R);o.append((r[0],a,b,r[2]))
    print('N',N,'最大 %.3f'%max(o)[0],'各',' '.join('%.2f'%u[0] for u in o),'裏返り',sum(u[3] for u in o),flush=True)
