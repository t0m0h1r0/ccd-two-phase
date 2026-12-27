"""#930 の段 2：2 項の形 e = A τ^p + B τ^q が、差のノルム d1・d2・d3 に課す不等式の照らし。標準の道具だけ。
使い方：git show 8c469baec3e2c7e88fb2bf385f4814ac2bf4ab7f:design/checks/842_kink_1/READ256_d_values.txt | python dan2.py
x = 2^p, y = 2^q, S = x + y, P = x y。D1 = S D2 - P D3（場の等式）から
  |S r2 - P| <= r1 <= S r2 + P （r1 = d1/d3, r2 = d2/d3）。左は |(x - r2)(y - r2) - r2^2| <= r1 と同じ。"""
import sys, math, random
d, k = {}, None
for l in sys.stdin:
    if l.startswith("d1"): k = 1
    elif l.startswith("d2"): k = 2
    elif l.startswith("d3"): k = 3
    elif not l.startswith("  "): k = None
    elif k: a, b = l.split(":"); d[(a.strip(), k)] = float(b)
r = {c: (d[(c, 1)] / d[(c, 3)], d[(c, 2)] / d[(c, 3)]) for c in {a for a, _ in d}}
# 1. 等式：乱数の場で
random.seed(0); worst = 0.
for _ in range(1000):
    p, q = random.uniform(.2, 6), random.uniform(.2, 6); A, B = [[random.gauss(0, 1) for _ in range(5)] for _ in "ab"]; x, y = 2 ** p, 2 ** q
    e = lambda t: [a * t ** p + b * t ** q for a, b in zip(A, B)]; E = [e(2. ** -i) for i in range(4)]; D = [[u - v for u, v in zip(E[i], E[i + 1])] for i in range(3)]
    worst = max(worst, max(abs(u - (x + y) * v + x * y * w) for u, v, w in zip(*D)) / max(map(abs, D[0])))
print(f"等式 D1 - S D2 + P D3 = 0 の外れ（乱数 1000 組、比）: {worst:.1e}")
# 2. 票の数
fit = lambda c, x, y: abs((x + y) * r[c][1] - x * y) <= r[c][0] <= (x + y) * r[c][1] + x * y
for c in ("T/3/L", "2T/3/L", "T/L", "T/3/H", "2T/3/H", "T/H"): print(f"{c}: r1 = {r[c][0]:.5f}, r2 = {r[c][1]:.5f}, r2^2 - r1 = {r[c][1] ** 2 - r[c][0]:.5f}, r2^2 + r1 = {r[c][1] ** 2 + r[c][0]:.5f}")
a1, a2 = r["T/3/L"]; b1, b2 = r["2T/3/L"]; s = math.sqrt(a2 * a2 - a1)
print(f"S <= {(a1 + b1) / (a2 - b2):.5f}（T/3 の下の限りと 2T/3 の上の限り）; T/3 と P <= S^2/4 から S <= {2 * a2 - 2 * s:.5f} か S >= {2 * a2 + 2 * s:.5f}")
print(f"T/3 だけ：両方の次数が log2(r2) = {math.log2(a2):.4f} より大きいか、両方が小さい。小さい側で p, q >= 1 なら (r2 - 2)^2 = {(a2 - 2) ** 2:.4f} >= {a2 * a2 - a1:.4f} が要る")
# 3. 格子で：どの (p, q) が残るか
step = .01; g = [i * step for i in range(1, 1201)]
def scan(cs, lo):
    o = [(p, q) for p in g if p >= lo - 1e-9 for q in g if q >= p and all(fit(c, 2 ** p, 2 ** q) for c in cs)]
    return "無い" if not o else f"{len(o)} 点。小さい方の次数 {min(a for a, _ in o):.2f}〜{max(a for a, _ in o):.2f}、大きい方 {min(b for _, b in o):.2f}〜{max(b for _, b in o):.2f}"
L3 = ("T/3/L", "2T/3/L", "T/L"); H3 = ("T/3/H", "2T/3/H", "T/H")
for name, cs, lo in (("軽い相 T/3 だけ、p,q>=1", L3[:1], 1), ("軽い相 2T/3 だけ、p,q>=1", L3[1:2], 1), ("軽い相 T だけ、p,q>=1", L3[2:], 1), ("軽い相 T/3 と 2T/3、p,q>=1", L3[:2], 1), ("軽い相 3 時刻、p,q>=1", L3, 1), ("軽い相 3 時刻、p,q>0", L3, .01), ("重い相 3 時刻、p,q>=1（対照）", H3, 1)): print(f"{name}: {scan(cs, lo)}")
for name, cs in (("軽い相 T/3", L3[:1]), ("軽い相 2T/3", L3[1:2]), ("軽い相 T", L3[2:]), ("重い相 3 時刻", H3)):
    q = [b for b in g if b >= 1 and all(fit(c, 4., 2 ** b) for c in cs)]; print(f"p = 2 を入れた時に残る q（{name}）: " + (f"{q[0]:.2f}〜{q[-1]:.2f}" if q else "無い"))
# 4. 余り：外れの大きさ。exc = S r2 - P - r1（d3 が単位、T/3 の軽い相）
exc = lambda x, y: (x + y) * a2 - x * y - a1
need = lambda c, x, y: max(0., abs((x + y) * r[c][1] - x * y) - r[c][0]) / (1 + x) / (1 + y)   # 差 3 つに同じ大きさ η d3 の足しを許す時に要る η
for name, cs in (("軽い相 T/3 と 2T/3", L3[:2]), ("軽い相 3 時刻", L3)):
    m = min((max(need(c, 2 ** p, 2 ** q) for c in cs), p, q) for p in g if p >= 1 for q in g if q >= p); print(f"p, q >= 1 で形を残すのに要る、差 1 つごとの足しの大きさ（各時刻の d3 が単位）の最小（{name}）: {m[0]:.4f}（p={m[1]:.2f}, q={m[2]:.2f}）")
for c in H3: print(f"p = 2 を入れた時に残る q（{c}）: " + str((lambda q: f"{q[0]:.2f}〜{q[-1]:.2f}" if q else "無い")([b for b in g if b >= 1 and fit(c, 4., 2 ** b)])))
m = min((need("T/H", 4., 2 ** q), q) for q in g if q >= 1); print(f"重い相 T で、片方が 2 次の時に要る足し: {m[0]:.4f}（q={m[1]:.2f}）")
m = min((exc(4., 2 ** q) / 5 / (1 + 2 ** q), q) for q in g if q >= 1); print(f"軽い相 T/3 で、片方が 2 次の時に要る足し: {m[0]:.4f}（q={m[1]:.2f}）")
print("3 つめの項 C τ^s が d1 の側に持つ大きさの下の限り（d1 が単位、T/3 の軽い相）:")
for p, q, t in ((1, 2, 3), (2, 3, 4), (2, 3, 5), (2, 4, 6), (1, 2, 4), (1.5, 2, 3), (2, 2.5, 3)):
    x, y, z = 2. ** p, 2. ** q, 2. ** t; print(f"  次数 {p}・{q}・{t}: {exc(x, y) / abs((1 - x / z) * (1 - y / z)) / a1:.2f}")
