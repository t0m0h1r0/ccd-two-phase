# 補間の分と 45° の角度を、族 φ_α で（元の台本の PIECE・KER だけを差し替える）
import sys,re,importlib,types
from fractions import Fraction as F
import gen
al={'ccd':F(-1,60),'c4':F(0)}[sys.argv[1]]
def load(name,fn):
    L=open(fn).read().split('\n'); i=[k for k,l in enumerate(L) if l.startswith('PIECE =')][0]; L[i]='PIECE = gen_.pieces(AL_)'; L[i+1]=''
    j=[k for k,l in enumerate(L) if l.startswith('KER =')][0]; L[j]=re.sub(r'^KER = \(.*?\)\)','KER = tuple(gen_.ker(AL_))',L[j]); 
    m=types.ModuleType(name); m.gen_=gen; m.AL_=al; m.__file__=fn; sys.modules[name]=m; exec(compile('\n'.join(L),fn,'exec'),m.__dict__); return m
I=load('685_interp_arb','685_interp_arb.py')
print(sys.argv[1],'KER',I.KER,flush=True)
if sys.argv[2]=='interp': I.main(*sys.argv[3:5],int(sys.argv[5]),int(sys.argv[6]))
else:
    load('685_arb_check','685_arb_check.py'); src=open('corner45.py').read(); src=src.replace('rho0 = F(87, 100)','rho0 = F(%s, 100)'%sys.argv[8]).replace('s2 = arb("0.34")**2','s2 = arb("%s")**2'%sys.argv[7]).replace('s_I = .34','s_I = %s'%sys.argv[7])
    g=dict(__name__='c45',__file__='corner45.py'); exec(compile(src,'corner45','exec'),g); print('Cabs',g['Cabs'],flush=True); g['main'](sys.argv[3],sys.argv[4],int(sys.argv[5]),int(sys.argv[6]),3)
