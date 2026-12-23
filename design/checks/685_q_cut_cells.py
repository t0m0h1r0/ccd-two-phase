"""#685 (Q)(a)：切れたセルの求積。A の r3r の道具（r3g.points、PAD=1）を読み込み、乱数の係数の 2 場の質量の対を、切れたセル ngc 点と 40 点で比べる（切れていないセルは 8 点）。
使い方：R3R_DIR=<道具の場所> N=16 NC=10 python 685_q_cut_cells.py"""
import os, sys, numpy as np
sys.path.insert(0, os.environ["R3R_DIR"])
import r3g as G
RM, R = G.RM, G.R
R.Space.PAD = 1
N, NC = RM.N, RM.NC
c = RM.make_c(NC, (0.31, 0.17), N); P = RM.space(c); S = P["S"]
rng = np.random.default_rng(0)
def gram(ngc):
    q = G.points(c, [(0, 0)], 8, ngc); out = {}
    for ph, (x, z, w) in q.items():
        B = G.bmat(S, ph, x, z)[0]; W = np.tile(w, 2); out[ph] = (B, W, x, z, w)
    return out
ref = gram(40)
for ngc in (8, 12, 16, 24):
    a = gram(ngc); line = []
    for ph in ("L", "H"):
        B, W = a[ph][:2]; Br, Wr = ref[ph][:2]; worst = 0
        for t in range(20):
            y = rng.standard_normal(B.shape[1]); v = rng.standard_normal(B.shape[1])
            qa = np.sum(W*(B@y)*(B@v)); qr = np.sum(Wr*(Br@y)*(Br@v))
            nn = np.sqrt(np.sum(Wr*(Br@y)**2)*np.sum(Wr*(Br@v)**2))
            worst = max(worst, abs(qa-qr)/nn)
        line.append("%s %.1e (area %.1e)" % (ph, worst, abs(a[ph][4].sum()-ref[ph][4].sum())))
    print("cut ngc=%2d vs 40:" % ngc, *line)
