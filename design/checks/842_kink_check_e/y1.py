"""initial state (s_000, the fit of the exact start field) of a real run: can each script's space read it? Only lengths and the start-field fit error are printed."""
import sys, os, json, math, numpy as np
which=sys.argv[1]; z=np.load(os.environ['S000']); c,y=z['c1'],z['y1']; N=24
W1=os.environ['K1DIR']; W2=os.environ['K2DIR']
sys.path.insert(0,W1); import real_kink1 as K
if which=='k1':
    L=K.lib(N); S=K.space_of(N,c)
    vel=lambda ph,x,z_: K.vel_at(S,ph,y,x,z_)
else:
    sys.path.insert(0,W2); import kink2_real as K2
    X=K2.Ctx(N); S=X.space(c)['S']; vel=lambda ph,x,z_: X.T3.vel(S,ph,y,x,z_)
print(which,'len(y)',len(y),'ndof',S.ndof)
try:
    for ph in 'LH':
        x,z_,w=S.pts[ph][:3]; u,v,bad=vel(ph,x,z_); a,b=K.exact_u(ph,x,z_,0.); print(ph,'start fit L2 error %.3e  norm %.3e'%(math.sqrt(w@((u-a)**2+(v-b)**2)), math.sqrt(w@(a*a+b*b))))
except Exception as e: print(type(e).__name__, str(e)[:200])
