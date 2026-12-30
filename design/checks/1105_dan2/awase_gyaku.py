# #1105 段 2：外側の向きを逆にしたセルで、2 本の δ_T を突き合わせる（主が書いた。台本 2 本と表は替えない）
# 使い方：python3 -I awase_gyaku.py <1105a-1230・1105b-1230 の作業の木を置いた所>
# 線（P 統括 8205908875。値の前に固定）：
#   |δ_T| がどちらかの台本で丸めの余裕（1e-10·J_T·S_T^(ア)）の 100 倍以上の T を「比べた」と数え、その全部を比べる。
#   合う：比べた T が 5 個以上で、全部が |δA − δB| ≤ 0.01·max(|δA|, |δB|)。5 個に届かなければ「比べられない」。超えが 1 つでも在れば「食い違い」。
# 形（流す前に固定）：試し 6 の細い楕円（台本 B の ellipse）と、右の端の尖った楕円（台本 A の tip）。N = 24。
# 場（流す前に固定）：台本 A の noise、大きさ 3e-2、種 1105 と 2105。向きは、切れたセルを 1 つずつ全部逆にする。
import sys, importlib.util
root = sys.argv[1]
ad = root + "/1105a-1230/design/checks/1105_yomi_a"
bd = root + "/1105b-1230/design/checks/1105_yomi_b"
sys.path.insert(0, ad)
import yomi as A, tameshi as TA


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m


B = load("yb", bd + "/yomi.py")
TB = load("tb", bd + "/tameshi.py")
N = 24
h = 1.0 / N
SHAPES = (("thin", TB.ellipse(N, 0.25, 0.35 * h, 0.5 + 0.31 * h + 1j * (12.5 * h + 0.01 * h))), ("tip", TA.tip(N)))
SEEDS = (1105, 2105)
n_cmp = n_over = n_fail = 0
worst = 0.0
for name, c in SHAPES:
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
        print("%s 種 %d：切れたセル %d（集まり%s）・比べた %d・1 %% 超え %d・読めない %d" % (name, seed, len(cells), "同じ" if same else "違う", m, over, fail), flush=True)
        n_cmp += m
        n_over += over
        n_fail += fail
word = "食い違い" if n_over else ("この形では比べられない" if n_cmp < 5 else "合う")
print("比べた T %d・1 %% 超え %d・読めない %d・差の比の最大 %.3e・%s" % (n_cmp, n_over, n_fail, worst, word))
sys.exit(0 if word == "合う" and not n_fail else 1)
