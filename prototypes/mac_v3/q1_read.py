"""Apply #640 G 7877993197's fixed lines to q1out (geom.json + flow JSONs)."""
import glob, json, math, os, sys
import numpy as np
O = sys.argv[1]
ESTS = ("E1", "E2", "E3a", "E3b", "E4")
g = json.load(open(os.path.join(O, "geom.json")))

def fw(x): return "丸め" if x <= 1e-12 else ("残る " if x >= 1e-3 else "") + "%.1e" % x

SF = {}
for n0 in (32, 64):
  print("## 静的（初期の体積率 n = %d）" % n0)
  print("| 行 | L∞ 全て | L∞ 窓だけ | L2 全て | 代わり | S_f | S_f/E1 | 合力 (x, y) |")
  s1 = None
  for r in [r for r in g["initial"] if r["n"] == n0]:
    SF[(r["est"], n0)] = r["Sf"]
    s1 = r["Sf"] if r["est"] == "E1" else s1
    q = r["Sf"] / s1
    print("| %s | %.2e | %s | %.2e | %d/%d (%.0f%%) | %.2e | %.2f %s | %s, %s |" % (r["est"], r["Linf"], "%.2e" % r["Linf_window"] if r["Linf_window"] is not None else "-",
          r["L2"], r["fallback"], r["cells"], 100 * r["fallback"] / r["cells"], r["Sf"], q, "下げる" if q <= 0.8 else "上げる" if q >= 1.25 else "差が無い",
          fw(r["force_rel"][0]), fw(r["force_rel"][1])))

print("\n## 厳密な円（R = 0.2・20 か所・L∞ の最大）")
ns = (32, 64, 128)
for est in ESTS:
    key = "Linf" if est in ("E1", "E2") else "Linf_window"
    e = [max(r[key] for r in g["exact"] if r["n"] == n and r["est"] == est) for n in ns]
    ea = [max(r["Linf"] for r in g["exact"] if r["n"] == n and r["est"] == est) for n in ns]
    fb = [sum(r["fallback"] for r in g["exact"] if r["n"] == n and r["est"] == est) / max(1, sum(r["cells"] for r in g["exact"] if r["n"] == n and r["est"] == est)) for n in ns]
    fl = [g["floor"][str(n)][est] for n in ns]
    s = [math.log2(e[0] / e[1]), math.log2(e[1] / e[2])]
    readable = [e[k] >= 1e3 * fl[k] and e[k + 1] >= 1e3 * fl[k + 1] for k in (0, 1)]   # each error vs its own n (line text; E 7878041720)
    if not all(readable):
        w = "丸めに近い：読まない"
    elif s[0] >= 1.8 and s[1] >= 1.8 and abs(s[0] - s[1]) <= 0.4:
        w = "傾き 4 の水準以上" if min(s) >= 3.6 else "傾き 2 の水準以上"
    elif all(0.7 <= v <= 1.3 for v in s):
        w = "1 次のまま"
    elif all(-0.3 <= v <= 0.3 for v in s):
        w = "収束しない"
    else:
        w = "読めない"
    frc = [max(max(r["force_rel"]) for r in g["exact"] if r["n"] == n and r["est"] == est) for n in ns]
    print("  %s の合力の最大（n = 32・64・128）：%s" % (est, "・".join(fw(v) for v in frc)))
    print("- %s：L∞（%s）%s → 傾き %.2f, %.2f → **%s**／全てのセル %s／代わり %s／δ_n %s" % (est, "全て" if key == "Linf" else "窓だけ",
          " ".join("%.2e" % v for v in e), s[0], s[1], w, " ".join("%.2e" % v for v in ea), " ".join("%.0f%%" % (100 * v) for v in fb), " ".join("%.0e" % v for v in fl)))

print("\n## 流れ")
runs = {}
for p in glob.glob(os.path.join(O, "*.json")):
    b = os.path.basename(p)
    if b == "geom.json": continue
    d = json.load(open(p)); n = d.get("n", 32)
    runs[(d["est"], bool(d["advect"]), n)] = d
def word(x): return "下げる" if x <= 0.5 else "上げる" if x >= 2 else "差が無い"
for n, advs in ((32, (True, False)), (64, (True,))):
    for adv in advs:
        print("\n### n = %d・移流%s" % (n, "あり" if adv else "なし"))
        print("| 行 | 状態 | P | P/P(E1) | P/P(E2) | 代わり | 秒 |")
        b1, b2 = runs.get(("E1", adv, n)), runs.get(("E2", adv, n))
        for est in ESTS:
            d = runs.get((est, adv, n))
            if d is None: print("| %s | （流していない・まだ） |" % est); continue
            P = d["parasitic_all"]
            fb = d["window_fallback"] / d["window_cells"] if d["window_cells"] else 0.0
            many = d["window_cells"] and fb >= 0.25
            def ww(b):
                if b is None or b is d: return "-"
                if d["status"] != "DONE": return "止まった（%s・%s 段まで）" % (d["blew"], d.get("steps"))
                x = P / b["parasitic_all"]
                return "%.3f %s" % (x, "代わりが多い：推定の比べとして読まない" if many else word(x))
            print("| %s | %s | %.6e | %s | %s | %s | %.0f |" % (est, d["status"], P, ww(b1), ww(b2),
                  "%d/%d (%.0f%%)" % (d["window_fallback"], d["window_cells"], 100 * fb) if d["window_cells"] else "-", d["seconds"]))
for est in ESTS:
    a, b = runs.get((est, True, 32)), runs.get((est, False, 32))
    if a and b: print("移流の有無 %s：P(なし)/P(あり) = %.3f" % (est, b["parasitic_all"] / a["parasitic_all"]))


def same(a, b):
    return abs(a / b - 1.0) <= 0.01


print("\n## 主因の読み（手順は #640 に流す前に固定：S_f の順と P の順）")
for n in (32, 64):
    rows = []
    for est in ("E1", "E2", "E3a", "E4"):
        d = runs.get((est, True, n))
        if d is None or (est, n) not in SF:
            continue
        if d["status"] != "DONE":
            continue
        if d["window_cells"] and d["window_fallback"] / d["window_cells"] >= 0.25:
            continue
        rows.append((est, SF[(est, n)], d["parasitic_all"]))
    if len(rows) < 3:
        print("n = %d：行が足りない（%d 行）：読まない" % (n, len(rows)))
        continue
    rev = []
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            a, b = rows[i], rows[j]
            if same(a[1], b[1]) or same(a[2], b[2]):
                continue
            if (a[1] < b[1]) != (a[2] < b[2]):
                rev.append((a[0], b[0]))
    print("n = %d：行 %s → %s%s" % (n, "・".join(r[0] for r in rows),
          "ばらつきの順と寄生流の順が合う" if not rev else "合わない", "" if not rev else "（逆の対：%s）" % "・".join("%s-%s" % p for p in rev)))
