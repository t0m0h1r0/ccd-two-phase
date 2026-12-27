"""#930 T1 の語を、固定の表（539b39df の V_930_t1_LINES.md）の字だけから作り直す。
読むのは出力の行の a・E・d3 だけ（札・Q・語の行は読まない）。標準の部品だけ。
使い方: python3 -I V_930_t1_go.py <t1_out.txt> [check]"""
import json, math, sys

T3 = ["T/3", "2T/3", "T"]
ORDER = [(r, t) for r in ("ρ_a", "ρ_b") for t in T3]
LV = {"薄": 0, "並": 1, "中": 2, "濃": 3}
lines = open(sys.argv[1], encoding="utf-8").read().splitlines()
rows = [json.loads(l[2:]) for l in lines if l.startswith("行 {")]
assert len(rows) == 12
R = {(r["相"], r["ρ"], r["時刻"]): r for r in rows}
assert len(R) == 12

def qs(e_num, a_num, e_den, a_den, eta):
    n, d = math.sqrt(e_num), math.sqrt(e_den)
    lo = (max(n - eta, 0) ** 2 / a_num, (d + eta) ** 2 / a_den)
    hi = ((n + eta) ** 2 / a_num, max(d - eta, 0) ** 2 / a_den)
    mid = (e_num / a_num, e_den / a_den)
    return lo, mid, hi

def fuda(lo, hi):
    ge = lambda p, k: p[0] >= k * p[1]          # 割らずに比べる
    gt = lambda p, k: p[0] > k * p[1]
    le = lambda p, k: hi[1] > 0 and p[0] <= k * p[1]
    lt = lambda p, k: hi[1] > 0 and p[0] < k * p[1]
    if ge(lo, 16): return "濃"
    if ge(lo, 4) and lt(hi, 16): return "中"
    if gt(lo, 0.25) and lt(hi, 4): return "並"
    if le(hi, 0.25): return "薄"
    return "不"

div = lambda p: p[0] / p[1] if p[1] > 0 else math.inf

def row(ph, rho, t):
    r = R[(ph, rho, t)]
    a, E = r["a"], r["E"]
    inner = ["内"] if ph == "軽い相" else ["内 a", "内 b"]      # 外は入れない
    expect = set(inner) | {"結び・古い", "結び・新しい"} | (set() if ph == "軽い相" else {"外"})
    assert set(a) == set(E) == expect
    old, new = "結び・古い", "結び・新しい"
    aj, Ej = a[old] + a[new], E[old] + E[new]
    ai, Ei = sum(a[k] for k in inner), sum(E[k] for k in inner)
    eta = 1e-4 * r["d3"]
    lo, mid, hi = qs(Ej, aj, Ei, ai, eta)
    alpha = aj / (aj + ai)
    Q = div(mid)
    nlo, nmid, nhi = qs(E[new], a[new], E[old], a[old], eta)
    return dict(lo=div(lo), Q=Q, hi=div(hi), fuda=fuda(lo, hi), alpha=alpha,
                sigma=Q * alpha / (1 - alpha + Q * alpha), eta=eta,
                nlo=div(nlo), n=div(nmid), nhi=div(nhi),
                new_frac=a[new] / (aj + ai), old_frac=a[old] / (aj + ai),
                share_outside=1 - Ej / (Ej + Ei))

def word(f):   # f: 6 行の札（ORDER の順）。順 2〜9 を全部当てて、最初を取る
    hits = []
    if "不" in f: hits.append((2, "言えない（線の上か床）"))
    else:
        s = set(f)
        if s == {"濃"}: hits.append((3, "甲：結びの升に偏る"))
        if s == {"薄"}: hits.append((4, "丙：切れていない升に偏る"))
        if s == {"並"}: hits.append((5, "乙：結びの升に偏っていない"))
        if s <= {"並", "中"} and "中" in s: hits.append((6, "庚：分かれない（端で濃いが、滑らかな場でも出る大きさ）"))
        a, b = f[:3], f[3:]
        if len(set(a)) == 1 and len(set(b)) == 1 and abs(LV[a[0]] - LV[b[0]]) >= 2:
            hits.append((7, "丁：在りかが刻みで替わる"))
        if all(x == y for x, y in zip(a, b)) and max(LV[x] for x in a) - min(LV[x] for x in a) >= 2:
            hits.append((8, "戊：在りかが時刻で替わる"))
    hits.append((9, "己：言えない（そろわない）"))
    return hits[0], hits

res = {}
for ph in ("軽い相", "重い相"):
    res[ph] = [row(ph, rho, t) for rho, t in ORDER]
    for (rho, t), v in zip(ORDER, res[ph]):
        d16, d4 = v["lo"] / 16, v["lo"] / 4
        print(f"{ph} {rho} {t}: α={v['alpha']:.5f} Q_下={v['lo']:.6f} Q={v['Q']:.6f} Q_上={v['hi']:.6f} "
              f"σ={v['sigma']:.4f} 札={v['fuda']} Q/16={v['Q']/16:.4f} 16との差={(v['Q']/16-1)*100:+.1f}% "
              f"η幅=±{max(v['hi']/v['Q']-1,1-v['lo']/v['Q']):.1e} Q′={v['n']:.4f}[{v['nlo']:.4f},{v['nhi']:.4f}] "
              f"新/相={v['new_frac']:.4f} 古/相={v['old_frac']:.4f} 内の割合={v['share_outside']:.4f}")
    f = [v["fuda"] for v in res[ph]]
    top, hits = word(f)
    res[ph + "語"] = top
    print(f"{ph}の札 {'・'.join(f)} → 順 {top[0]} {top[1]}（当たる順の全部 {[h[0] for h in hits]}）")

L, H = res["軽い相語"], res["重い相語"]
if L[0] == 3:
    v = res["軽い相"]
    z = ("甲′" if all(x["nlo"] >= 16 for x in v) else "甲″" if all(x["nhi"] <= 1 / 16 for x in v) else "新旧の別は言えない")
    print("添え", z)
else:
    print("添え：甲でないので付けない")
if H[0] in (1, 2, 9): print("対照の文：対照からは何も言えない")
elif H == L: print("対照の文：重い相も同じ語。軽い相だけの印ではない")
else: print(f"対照の文：重い相の語は〔{H[1]}〕")

if len(sys.argv) > 2:   # ここから照らし（自分の答えを固めた後）
    bad, big = [], {}
    for (ph, rho, t), r in R.items():
        v = res[ph][ORDER.index((rho, t))]
        for mine, key in (("lo", "Q_下"), ("Q", "Q"), ("hi", "Q_上"), ("sigma", "σ"), ("eta", "η"), ("alpha", "α"),
                          ("nlo", "Q′_下"), ("n", "Q′"), ("nhi", "Q′_上")):
            d = abs(v[mine] / r[key] - 1)
            big[key] = max(big.get(key, 0), d)
            if d > 1e-12: bad.append((ph, rho, t, key, v[mine], r[key]))
        if v["fuda"] != r["札"]: bad.append((ph, rho, t, "札", v["fuda"], r["札"]))
    print("照らし 数の相対の差の最大", {k: f"{x:.1e}" for k, x in big.items()})
    print("照らし 食い違い", bad)
