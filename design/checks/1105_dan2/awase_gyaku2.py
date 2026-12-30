# #1105 段 2：向きを逆にしたセルの突き合わせ、2 回目の組（主が書いた。台本 2 本と表は替えない）
# 使い方：python3 -I awase_gyaku2.py <1105a-1230・1105b-1230 の作業の木を置いた所>
# 1 回目の組（awase_gyaku.py）が届かなかった後に、形を選んで足した 2 回目の組（P 統括 8205932163）。1 回目の 3 個は足さない。
# 線（8205908875 のまま）：|δ_T| がどちらかで丸めの余裕（1e-10·J_T·S_T^(ア)）の 100 倍以上の T を全部比べる。
#   合う：比べた T が 5 個以上で、全部が |δA − δB| ≤ 0.01·max(|δA|, |δB|)。届かなければ「比べられない」。超えが 1 つでも在れば「食い違い」。
# 形（流す前に固定）：x = cx + a cos t、y = cy + b sin t (1 + k cos t)。k > 0 は右の端が太く左の端が尖る向き、k < 0 は逆。下の 9 個。
# 場（流す前に固定）：台本 A の noise、大きさ 3e-2、種 3105 と 4105。向きは、切れたセルを 1 つずつ全部逆にする。
import sys, importlib.util
import numpy as np
root = sys.argv[1]
ad = root + "/1105a-1230/design/checks/1105_yomi_a"
bd = root + "/1105b-1230/design/checks/1105_yomi_b"
sys.path.insert(0, ad)
import yomi as A, tameshi as TA


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


B = load("yb", bd + "/yomi.py")


def shape(N, a, b, k, fx, fy):
    """N は格子。中心は (0.5 + fx/N, 0.5 + fy/N)"""
    n = 2 * N // 3
    t = 2 * np.pi * np.arange(n) / n
    return TA.interp(complex(0.5 + fx / N, 0.5 + fy / N) + a * np.cos(t) + 1j * b * np.sin(t) * (1 + k * np.cos(t)))


# (名, N, a, b, k, fx, fy)
SHAPES = (("p1", 24, 0.27, 0.09, 0.3, 0.13, 0.50), ("p2", 24, 0.27, 0.09, -0.3, 0.41, 0.37),
          ("p3", 24, 0.24, 0.11, 0.2, 0.62, 0.71), ("p4", 36, 0.28, 0.08, 0.3, 0.23, 0.50),
          ("p5", 36, 0.28, 0.08, -0.3, 0.57, 0.29), ("p6", 36, 0.25, 0.11, -0.2, 0.79, 0.63),
          ("p7", 48, 0.29, 0.07, 0.3, 0.33, 0.50), ("p8", 48, 0.29, 0.07, -0.3, 0.67, 0.41),
          ("p9", 48, 0.26, 0.10, 0.2, 0.11, 0.57))
SEEDS = (3105, 4105)
n_cmp = n_over = n_fail = 0
worst = 0.0
for name, N, ax, bx, k, fx, fy in SHAPES:
    c = shape(N, ax, bx, k, fx, fy)
    for seed in SEEDS:
        y = TA.noise(c, N, seed, 3e-2)
        qa = A.read_state(c, y, N, TA.RHO)
        cv = B.Curve(c, N)
        st = B.State(cv, y)
        cells = sorted(qa["cells"])
        same = set(cells) == set(cv.cut)
        m = over = fail = 0
        for cell in cells:
            horiz = qa["cuts"]["cut"][cell]
            try:
                a = A.cell_read(qa["cv"], qa["fld"], qa["cuts"], TA.RHO, cell, not horiz)
                b = B.cell_read(st, cell, TA.RHO, gyaku=(cell,))
            except Exception as e:
                fail += 1
                print("%s 種 %d セル %s 読めない %s: %s" % (name, seed, cell, type(e).__name__, str(e)[:200]), flush=True)
                continue
            ra = abs(a["delta"]) / (1e-10 * a["J"] * a["S_a"]) if a["J"] else 0.0
            rb = abs(b["delta"]) / (1e-10 * b["J"] * b["Sa"]) if b["J"] else 0.0
            if max(ra, rb) < 100:
                continue
            rel = abs(a["delta"] - b["delta"]) / max(abs(a["delta"]), abs(b["delta"]))
            m += 1
            over += rel > 0.01
            worst = max(worst, rel)
            print("%s 種 %d セル %s δA %.9e δB %.9e 差の比 %.2e 余裕の倍 A %.2e B %.2e" % (name, seed, cell, a["delta"], b["delta"], rel, ra, rb), flush=True)
        print("%s N=%d 種 %d：切れたセル %d（集まり%s）・比べた %d・1 %% 超え %d・読めない %d" % (name, N, seed, len(cells), "同じ" if same else "違う", m, over, fail), flush=True)
        n_cmp += m
        n_over += over
        n_fail += fail
word = "食い違い" if n_over else ("この形では比べられない" if n_cmp < 5 else "合う")
print("比べた T %d・1 %% 超え %d・読めない %d・差の比の最大 %.3e・%s" % (n_cmp, n_over, n_fail, worst, word))
sys.exit(0 if word == "合う" and not n_fail else 1)
