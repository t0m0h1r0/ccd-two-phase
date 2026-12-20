# (2)(3) 薄膜：直交化した Gram（χ̂ の列を ρ-L² で規格化・φ̃ に ρ-直交化）の固有値 λ₁≤…≤λ₆（m=3）の w→0・r_f→∞。厳密な有理数→mpmath 80 桁。3 つの配置：(A) 同じセルの開いた内部（膜内に節点なし）・(B) 膜が節点を含む・(C) 端が節点に一致。
import sys, io, contextlib, os, time
os.environ['OMP_NUM_THREADS']='1'
from multiprocessing import Pool
from fractions import Fraction as F
import mpmath as mp
sys.path.insert(0,'.')
import s202_thin_film_exact as E
def job(a):
    cfg,p,rf=a; w=F(1,2**p)
    if cfg=='A': s1=F(12)+F(1,4); s2=s1+w
    elif cfg=='B': s1=F(12)-w/2; s2=F(12)+w/2
    else: s1=F(12); s2=F(12)+w
    G=E.build_system(s1,s2,F(rf),3); ev,d=E.orth_eigs(G,3)
    return (cfg,p,rf,[mp.nstr(x,8) for x in ev],[mp.nstr(x,6) for x in d])
if __name__=='__main__':
    t0=time.time()
    jobs=[(c,p,rf) for c in 'ABC' for p in (1,2,3,4,5,6,7,8,9) for rf in (1,1000,10**6)]
    with Pool(16) as pool: res=pool.map(job,jobs,chunksize=1)
    with open('s204_thin_film.out','w') as f:
        for cfg,p,rf,ev,d in res: f.write("配置=%s w=2^-%d r_f=%g：λ=%s｜列のノルム=%s\n"%(cfg,p,rf,"  ".join(ev),"  ".join(d)))
        f.write("経過 %.0f 秒\n"%(time.time()-t0))
    print("done %.0f s"%(time.time()-t0))
