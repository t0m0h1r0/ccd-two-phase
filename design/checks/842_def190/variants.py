"""字が足りない・読み方が分かれる所を、別に置いた時の 1 歩後のずれ（格子 N、既定の置き方との差。自分の読み手だけ）"""
import sys, importlib.util, numpy as np
sp_ = importlib.util.spec_from_file_location("m", sys.argv[1]); C = importlib.util.module_from_spec(sp_); sp_.loader.exec_module(C); N = int(sys.argv[2]); base = dict(C.OPT)
def run(**k):
    f = {a: k.pop(a) for a in list(k) if a.startswith('_')}; C.OPT.update(base); C.OPT.update(k); r = C.Run(N)
    for a in f.values(): a(r)
    r.step(); C.OPT.update(base); return r
b = run(); 
def rep(nm, r):
    e = [np.abs(r.c-b.c).max()]
    for al in (0, 1):
        x, y, w = b.S.pts[al]; d = C.vel(N, r.y, al, x, y)-C.vel(N, b.y, al, x, y); e += [np.sqrt(np.sum(w[:, None]*d**2)), np.abs(d).max()]
    print('%-34s 曲線 %.1e | L %.1e %.1e | H %.1e %.1e' % (nm, *e), flush=True)
for k in (dict(outer_split='cell'), dict(minsample='mid'), dict(init_ns=21), dict(theta_e='interp'), dict(theta_max='dev'), dict(theta_mean='arc'), dict(load_pts='step'), dict(tie='yx'), dict(theta_on=False)):
    try: rep(str(k), run(**k))
    except Exception as e: print(k, 'error', e)
def pat(nm, obj, attr, new):
    old = getattr(obj, attr); setattr(obj, attr, new(old))
    try: rep(nm, run())
    except Exception as e: print(nm, 'error', e)
    finally: setattr(obj, attr, old)
pat('全部の点 +2 点（Gauss）', C, 'quad', lambda o: (lambda c, a, n, s: o(c, a+2, n+4, s)))
pat('歩の点だけ 12x12/24x24→14/28', C, 'quad', lambda o: (lambda c, a, n, s: o(c, 14, 28, s) if a == 12 else o(c, a, n, s)))
