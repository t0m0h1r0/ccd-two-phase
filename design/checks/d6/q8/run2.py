from m2 import *
import time
def mk(N,r,kind,a):
    phi=a if kind=='B' else .5;g=G(N,r,(7*N//16+phi)/N);tau=g.h**2;th={'A':a,'B':.3,'C':0,'D':.5}[kind]
    O,sw=ops(g,kind,th,tau)
    if kind=='B':
        C=g.cross(g.space(th*tau),g.space(th*tau+g.h));s,za,zc=O[-1];O[-1]=(C@s,za,C@zc)
    return O,sw,tau
if sys.argv[1]=='tools':
    for k,a in(('D',0),('A',.5),('B',.25),('B',.5),('C',0)):
        O,sw,tau=mk(8,10,k,a);nt=16;d,sv,F,Ft,n=gain(O,tau,nt,True);print('T3',k,d,'T4',gain(O,tau,nt)/sv-1,'未知',n)
    for N in(16,64):
        for a in(.25,.5,.75):
            O,sw,_=mk(N,10,'B',a);print('T5',N,a,'1 周期で替わる半歩',sw,'（線が通るのは 2）','max‖S‖-1 %.1e'%(max(np.linalg.norm(o[0],2) for o in O)-1))
else:
    Ns=[16,32,64,128,256] if len(sys.argv)<3 else list(map(int,sys.argv[2].split(',')))
    for r in map(int,sys.argv[3].split(',')):
        for k,aa in(('A',(.1,.5,.9)),('C',(0,)),('D',(0,)),('B',(.25,.5,.75))):
            for a in aa:
                R=[];t=time.time()
                for N in Ns:
                    O,sw,tau=mk(N,r,k,a);R.append(gain(O,tau,round(.25/tau)))
                R=np.array(R);print(r,k,a,'Γ',R.round(4),'傾き',(-np.log2(R[1:]/R[:-1])).round(3),'%.0fs'%(time.time()-t),flush=True)
