from pv3 import *
import pv3,scipy.linalg as sl
src=p.split("    if con:")[0]
# 行列だけを返す版: M(重みつきの速度)、拘束 C、三角の重心
q=p.split("    if cut:")[0]+"    C=None\n    if con:"+p.split("    if con:")[1].split("        Q,Rr=")[0]+"    return m,M,C,w\n"
q=q.replace("def proj(","def mats(");exec(q,G);mats=G['mats']
def norms(N,cx,cy,R,con,al=.75):
    r=mats(N,cx,cy,R,con)
    if r is None: return None
    m,M,C,w=r;h=1/N
    if con: C=C/np.linalg.norm(C,axis=1)[:,None];Q=sl.qr(C.T)[0][:,len(C):];M=M@Q
    # 列の長さをそろえて直交化（階数落ちは特異値で見る）
    M=M/np.linalg.norm(M,axis=0);B,Rr,_=sl.qr(M,mode='economic',pivoting=True);d=np.abs(np.diag(Rr));k=(d>1e-12*d[0]).sum();B=B[:,:k]
    cc=np.array([t[3] for t in m.tri]);ar=np.zeros(len(m.P))
    for t in m.tri: ar[t[0]]+=t[2]
    ks=int(ar.argmin());e=min(m.arcs,key=lambda e:np.linalg.norm(np.subtract(*m.X[list(e)])))
    out=[]
    for x0 in (m.X[m.P[ks]].mean(0),m.X[list(e)].mean(0),np.array([cx,cy+R]),np.array([.9,.13])):
        s=np.repeat((((cc-x0)**2).sum(1)+h*h)**(al/2),2)
        a=(s[:,None]*B);b=B/s[:,None];La=np.linalg.cholesky(a.T@a);out.append(np.sqrt(np.linalg.eigvalsh(La.T@(b.T@b)@La)[-1]))
    return max(out),out,len(M)-0,k,M.shape[1]
if __name__=='__main__':
    # 道具の行: 射影が恒等でない事・小さい N で直に組んだノルムとの一致
    m,M,C,w=mats(8,.5,.5,.2625,0);U=np.linalg.qr(M/np.linalg.norm(M,axis=0))[0];cc=np.array([t[3] for t in m.tri]);s=np.repeat((((cc-np.array([.5,.7625]))**2).sum(1)+1/64)**.375,2)
    print('道具 直のノルム %.6f 台本 %.6f'%(np.linalg.norm((U/s[:,None])@(U.T*s),2),norms(8,.5,.5,.2625,0)[1][2]),flush=True)
    top={}
    for N in (8,16,32):
        for con in (0,1):
            v=[norms(N,.5,.5,.25+e/N,con) for e in (1e-1,1e-2,1e-3,1e-4,1e-5)];g=[x[0] for x in v];top[N,con]=max(g)
            print('D1 N',N,'M_T' if con else '拘束なし',['%.3f'%x for x in g],'最大/最小 %.3f'%(max(g)/min(g)),'階数',[(x[3],x[4]) for x in v][-1],flush=True)
    print('D2 32/16 拘束なし %.3f M_T %.3f'%(top[32,0]/top[16,0],top[32,1]/top[16,1]))
    rng=np.random.default_rng(7);o=[]
    while len(o)<20:
        c=.45+.1*rng.random(2);R=.2+.1*rng.random()
        try: r=norms(16,*c,R,1)
        except TypeError: r=None
        if r: o.append(r[0])
    print('D3 最大 %.3f 中央値 %.3f 比 %.3f'%(max(o),np.median(o),max(o)/np.median(o)))
