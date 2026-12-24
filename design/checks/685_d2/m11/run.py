from step import *
import json
N=int(sys.argv[1]);mt=int(sys.argv[2]);useS=int(sys.argv[3]);E=(1e-1,1e-2,1e-3,1e-4,1e-5);h=1/N
print('N',N,'M_T',mt,'S',useS)
for lab in ('帽子','節点+','節点-'):
    T={}
    for e in E:
        if lab=='帽子': c,R=(.5,.5),.25+e/N
        else:
            c=(.5131,.4873);nd=np.array([round(.69*N)/N,round(.66*N)/N]);R=np.hypot(nd[0]-c[0],nd[1]-c[1])+(1 if lab[-1]=='+' else -1)*e*h
        C1,er,chk,em=one(N,c,R,mt,useS)
        ks=caps(C1) if lab=='帽子' else [int(np.argmin(C1.ar))]
        M=[meas(C1,er,k) for k in ks]
        for i in ('I0','I1','I2','I3'):
            g=max(M,key=lambda m:m[i][0]);T.setdefault(i,[]).append((g[i][0],g[i][1],g[i][2],[m[i][0] for m in M]))
        T.setdefault('eta',[]).append(max(C1.ar[k] for k in ks)/h**2);T.setdefault('chk',[]).append(chk)
    print(lab,'η',['%.1e'%x for x in T['eta']],'拘束 %.0e'%max(T['chk']))
    for i in ('I0','I1','I2','I3'):
        p=np.array([x[0] for x in T[i]]);Eb=np.array([x[1] for x in T[i]]);sl_=lambda v:['%.2f'%x for x in np.diff(np.log10(v))/-1]
        s='  %s φ %s 傾き(ε) %s 最大/最小 %.2f | E %s'%(i,['%.2e'%x for x in p],sl_(p),p.max()/p.min(),['%.2e'%x for x in Eb])
        if lab=='帽子': hl=1/(2*np.sqrt(2*.25*N*np.array(E)));s+=' φ/(E h/ℓ) %s | 4 つ(ε=1e-5) %s'%(['%.2f'%x for x in p/Eb/hl],['%.1e'%x for x in T[i][-1][3]])
        print(s,flush=True)
