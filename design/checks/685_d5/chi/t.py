import numpy as np
W,a0=4.,1.;D=W-a0
def c11(v):  v=np.clip(v,0,1);return np.where(v<.5,4*v,4*(1-v))      # -chi' of piecewise quadratic step
def c2(v):   v=np.clip(v,0,1);return 30*v*v*(1-v)**2
gx,gw=np.polynomial.legendre.leggauss(80)
def ex(f,a,b,br):
    p=np.r_[a,np.sort([q for q in br if a<q<b]),b];return sum((v-u)/2*np.sum(gw*f((u+v)/2+(v-u)/2*gx)) for u,v in zip(p[:-1],p[1:]))
for nm,f in(('C11',c11),('C2',c2)):
  for end,c in(('a0',a0),('W',W)):
    r=[]
    for n in(8,12,16,24,32,48,64):
        x,w=np.polynomial.legendre.leggauss(n);x=(x+1)/2;w=w/2;m=0
        for t in np.linspace(.02,.48 if nm=='C11' else .98,2000):
            s=c-t if end=='a0' else c-(1-t)            # piece [s,s+1] holds the line, mid kink of C11 excluded
            br=(a0,a0+D/2,W)
            if nm=='C11' and s<a0+D/2<s+1: continue
            g=lambda y:f((y-a0)/D)*(1+.5*(y-s))
            m=max(m,abs(np.sum(w*g(s+x))-ex(g,s,s+1,br)))
        r.append(m)
    print(nm,end,['%.1e'%q for q in r],'slope %.2f'%np.polyfit(np.log([8,12,16,24,32,48,64]),np.log(np.array(r)+1e-300),1)[0])
