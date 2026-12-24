from c8 import *
# 1 回の field で全部の切れたセルの上限を取る: 18 係数を全セル同時に（各セルは自分の側の Q2 だけ読む）
class All:
    def __init__(s,N,c): s.N=N;s.k=c.reshape(2,3,3)
    def __call__(s,P,cl=None):
        cl=np.floor(P*s.N).astype(int) if cl is None else np.asarray(cl);t=P*s.N-cl;return np.einsum('dij,iq,jq->qd',s.k,L(t[:,0]),L(t[:,1]))
def supall(N,c,R):
    cols=[];bad=0
    for q in range(Wh.shape[1]):
        w=All(N,Wh[:,q]);f,b_,cut=field(N,c,R,w);bad+=b_
        cols.append({z:np.array([t[3] for t in f[z]])-w(np.array([t[:3] for t in f[z]]).mean(1),np.tile(z,(len(f[z]),1))) for z in cut})
    r={z:max(np.linalg.norm(np.array([d[z][i] for d in cols]),2) for i in range(len(cols[0][z]))) for z in cols[0]}
    z=max(r,key=r.get);return r[z],z,bad,f[z]
if __name__=='__main__':
    rng=np.random.default_rng(11)
    c=np.array([.41,.437]);w=lambda P,cl=None:np.tile([1.,2.],(len(P),1));f,_,_=field(24,c,.25,w);print('道具 一様な場',max(abs(t[3]-[1,2]).max() for T in f.values() for t in T))
    for N,nt in ((8,120),(24,60),(48,25),(96,8)):
        b=(0,);bad=0
        for t in range(nt):
            q=rng.random(2);c=.45+.1*q
            if t%3==1: c[0]=.5+10**(-rng.uniform(1,5))/N
            R=.25 if t%2 else (np.round((c[1]+.25)*N)/N-c[1])+rng.choice([1,-1])*10**(-rng.uniform(.3,5))/N
            r=supall(N,c,R);bad+=r[2];b=max(b,r[:2]+(tuple(c),R),key=lambda u:u[0])
        r=supall(N,np.array(b[2]),b[3]);print('N',N,'置き方',nt,'上限 %.2f 裏返り %d セル %s'%(b[0],bad,b[1]),sorted(set(tuple(float(v) for v in np.round(t[0]*N-np.array(b[1]),3)) for t in r[3])),flush=True)
