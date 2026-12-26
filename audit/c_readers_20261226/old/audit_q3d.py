import numpy as np
exec(open('audit_q3c.py').read().split("Sa,Sb=6,5")[0])
def sup(Sa,Sb,layers,lo,hi):
    # last R in grid with disconnect
    best=None
    for R in np.arange(lo,hi,0.25):
        if disc(Sa,Sb,layers,R,n=0.05,m=61,minA=0.01): best=R
    return best
for Sa,Sb in [(6,5),(4,4),(6,6),(8,5)]:
    a,b=Sa+2,Sb+2
    print((Sa,Sb),"sup R ~",sup(Sa,Sb,1,2.0,max(a,b)*1.3),"Q'=",(a,b),"max/2=",max(a,b)/2,"diag/2=%.2f"%(np.hypot(a,b)/2))
