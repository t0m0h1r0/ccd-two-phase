s=open('../old/o3.py').read()
def rep(a,b):
    global s; assert s.count(a)==1,(s.count(a),a); s=s.replace(a,b)
# form (I): cut at the images / preimages of the mid-step grid lines (the folds) as well
rep("    ra=rule(p,k,cx(1),[k[1]-1,k[1],k[1]+1],o1,n,Gen(D,e[0],e[1],c) if c else None); rb=rule(p,k,cx(-1),[k[1],k[1]+1],o2,nn or n)",
"""    fx=lambda s_:[v for v in (k[0]+j+s_*D*e[0]/2 for j in (-1,0,1,2)) if k[0]<v<k[0]+1] if CUTF else []
    fy=[k[1]+j-D*e[1]/2 for j in (-1,0,1,2)] if (CUTF and e[1]) else []
    tr=Gen(D,e[0],e[1],c); ra=rule(p,k,cx(1)+fx(1),[k[1]-1,k[1],k[1]+1]+fy,o1,n,tr); rb=rule(p,k,cx(-1)+fx(-1),[k[1],k[1]+1],o2,nn or n)
    if ra is not None and rb is not None and not ph.full(*K):   # tool: does a fold line run inside a strip of form (A)?
        y0=tr.inv(ra[0],ra[1]); q_=D*e[1]/2; m_=np.floor(y0); up=(y0-m_)>1-q_; see=any(min(ra[2][(m_==j)&up].sum(),ra[2][(m_==j)&~up].sum())>1e-6 for j in set(m_)) if e[1] else False
        SEE.append((K,see,ra,rb))""")
rep("def swap(ph)","CUTF=False; SEE=[]\ndef swap(ph)")
i=s.index("def places()"); s=s[:i]
s+='''
def cfg():
    L=[]
    for r in (20.,6.):
        for t,m in (('in',x2),('out',x4)):
            for nm,ph,ct,dl in m.cases(r):
                if 'vertex' in nm: L.append(('%s r=%g %s'%(t,r,nm.replace('tangential','').strip()),ph,ct,(1.,1.)))
    return L
if __name__=='__main__':
    t0=time.time(); V={}; mode=sys.argv[1]; C=cfg(); assert len(C)==6,len(C)
    for N in ((24,) if mode=='T' else (24,72)):
        for nm,ph,ct,d in (C[:1] if mode=='T' else C):
            for form in ('A','I'):
                CUTF=form=='I'; SEE.clear(); tl,v=run_old(ph,ct,4,d,1.8/N,(2*np.pi/N)**2,t5=(mode=='T'))
                if mode=='T': print('T5 same rule',form,tl['maxmu']); continue
                es=[epK(a,b,K) for K,_,a,b in SEE]; print('N=%d %-28s (%s) | cut K %d fold seen %d | eps cut max %.1e all %.1e | T1 %.1e T2 %.1e T3 %.1e T4 %.1e | %.0fs'%(N,nm,form,len(SEE),sum(x[1] for x in SEE),max(es),v['ep'],tl['T1'],tl['T2'],tl['T3'],tl['T4'],time.time()-t0),flush=True)
                V['N=%d %s (%s)'%(N,nm,form)]=v; json.dump(V,open('val.json','w'),indent=1,default=str)
'''
open('o5.py','w').write(s)
