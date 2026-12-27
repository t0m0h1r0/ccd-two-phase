"""厳密な円だけ。時刻 T/3 で、一番近い格子の角をまたぐだけ曲線をずらした時、表の違う升の面積の割合（門 2 の (イ)、線 .01）がどうなるか。状態は開かない。"""
import sys, os, importlib.util, math, numpy as np
TREE = os.path.abspath(sys.argv[1]); sp = importlib.util.spec_from_file_location("t1", os.path.join(TREE, "design/checks/930/t1.py")); t1 = importlib.util.module_from_spec(sp); sp.loader.exec_module(t1); t1.parts(48); K = t1.K; N = 48
c = K.centre(.025); g = np.arange(49) / 48; X, Z = np.meshgrid(g, g, indexing="ij"); s = np.hypot(X - c[0], Z - c[1]) - .26; i = np.unravel_index(np.abs(s).argmin(), s.shape); n = complex(X[i] - c[0], Z[i] - c[1]); n /= abs(n); print("角", i, "符号つきの距離 %.3e" % s[i])
c0 = K.curve_at(48, .025); S0 = t1.space(c0)
for d in (1e-6, 1e-5, 3e-5, 6e-5, 1e-4):
    for sg in (1, -1):
        S = t1.space(c0 + sg * d * n); o = []
        for p in "LH": dif = t1.around(S.tab[p] != S0.tab[p]); x, z, w = S0.pts[p]; a = t1.sums(t1.codes(S0, p, 1), w) if False else None; q = t1.around(S0.tab[p] != -1); ij = t1.cell_of(S0, p); r = np.hypot(*[(v - k) - np.round(v - k) for v, k in ((x, c[0]), (z, c[1]))]); base = w[(q[ij]) | (r < .45)].sum(); o.append("%s 升 %d 割合 %.4f" % (p, dif.sum(), w[dif[ij]].sum() / base))
        print("ずれ %+.0e：" % (sg * d), "、".join(o), flush=True)
