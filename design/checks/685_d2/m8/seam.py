import sys,os;os.chdir('../m7');sys.path.insert(0,'.')
from pv3 import *
import scipy.linalg as sl
q=p.split("    if cut:")[0]+"    return m,M,w\n";q=q.replace("def proj(","def mats(");exec(q,G);mats=G['mats']
if __name__=='__main__':
    for th in (0,.5):
        pr=None
        for N in (8,16,32):
            o=[]
            for e in (1e-3,1e-5):
                R=.25+e/N;m,M,w=mats(N,.5,.5,R,0);ar=np.zeros(len(m.P))
                for t in m.tri: ar[t[0]]+=t[2]
                bad=ar<1.01*ar.min();s=np.array([np.sqrt(th) if bad[t[0]] else 1. for t in m.tri]);MQ=M*np.repeat(s,2)[:,None]
                # λ = ‖M R^{-1}‖²、MQ = QR
                n=np.linalg.norm(MQ,axis=0);Rr=np.linalg.qr(MQ/n,mode='r');B=sl.solve_triangular(Rr,(M/n).T,trans='T').T;o.append((np.linalg.norm(B,2)**2,bad.sum()))
            l=[x[0] for x in o];print('G1 θ',th,'N',N,'λ ε=1e-3,1e-5: %.3f %.3f'%tuple(l),'(λ-1)h/R %.2f %.2f'%tuple((x-1)/N/.25 for x in l),'消した小片',o[0][1],'' if pr is None or th else '傾き %.2f'%np.log2((l[1]-1)/(pr-1)),flush=True);pr=l[1]
