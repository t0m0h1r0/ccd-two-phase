"""V-930：票 #930 の段 2 の数の確かめ（標準の部品だけ）。値は 8c469bae の READ256_d_values.txt の軽い相の速度（L）の字を写した物。"""
from fractions import Fraction as F
import math
D = {"T/3": ("2.518848e-05", "8.282261e-06", "1.546600e-06"), "2T/3": ("2.386620e-05", "6.912443e-06", "2.878123e-06"), "T": ("2.728544e-05", "9.606864e-06", "3.496357e-06")}
V = {t: tuple(F(x) for x in v) for t, v in D.items()}
def half(s): m, e = s.split("e"); return F(1, 2)*F(10)**(int(e) - len(m.split(".")[1]))          # 印字の最後の桁の半分
def box(t):                                                                                      # 丸めの幅を入れた r = d2/d3・R = d1/d3 の区間
    lo = [F(x) - half(x) for x in D[t]]; hi = [F(x) + half(x) for x in D[t]]
    return (lo[1]/hi[2], hi[1]/lo[2]), (lo[0]/hi[2], hi[0]/lo[2])
for t, (d1, d2, d3) in V.items(): print(t, "d2/d3 = %.7f" % (d2/d3), "d1/d3 = %.7f" % (d1/d3), "丸めの区間", ["%.7f %.7f" % (float(a), float(b)) for a, b in box(t)])
(r1, r1h), (R1, R1h) = box("T/3")
for t in ("2T/3", "T"):
    (_, r2h), (_, R2h) = box(t); up = (R1h + R2h)/(r1 - r2h); print("S の上限（T/3 と %s、丸め込み） %.6f" % (t, up), "< 17.75:", up < F(1775, 100))
q = lambda S: r1*S - R1h - S*S/4                                                                 # > 0 なら T/3 の下限 S r - R が P の上限 S^2/4 を超える（分数の比べ）
print("丸めの悪い側で q(4), q(17.75) > 0（上に凸だから間も全部 > 0）:", q(F(4)) > 0, q(F(1775, 100)) > 0)
s = math.sqrt(float(r1*r1 - R1h)); print("禁止の端（丸めの悪い側） %.6f %.6f" % (2*(float(r1) - s), 2*(float(r1) + s)))
print("\n(p, q) ごとの、2 項の形から外れるのに要る残り |S d2 - P d3| - d1（d1 に対する割合）")
def need(t, X, Y): d1, d2, d3 = map(float, V[t]); return max(abs((X + Y)*d2 - X*Y*d3) - d1, d1 - (X + Y)*d2 - X*Y*d3, 0.)/d1
for p, qq in ((1, 1), (1, 1.5), (1.5, 1.5), (1, 2), (2, 2), (2, 3), (2, 4), (3, 3), (4, 4), (.5, 1), (.85, .85)): print((p, qq), {t: "%.3f" % need(t, 2**p, 2**qq) for t in V})
def tol(t, X, Y): d1, _, d3 = map(float, V[t]); return need(t, X, Y)*d1/d3/(2*(1 + X)*(1 + Y))       # 走り 1 本ごとの乱れ eps（d3 の割合）
g = [1 + .01*i for i in range(701)]
b = min((max(tol("T/3", 2**p, 2**qq), tol("2T/3", 2**p, 2**qq)), p, qq) for i, p in enumerate(g) for qq in g[i:])
print("格子の上（p, q = 1〜8、幅 .01）で、2 時刻を同時に通すのに要る 1 本ごとの乱れの最小（同じ時刻の d3 の割合、丸めの保証なし） %.4f  p, q = %.2f %.2f" % b)
