"""2 本の読みを、札・行・線の内外・超え・紙の語・値で比べ、食い違いを、作った記録の形（無傷・設定・NaN・壊れ）で分ける"""
import collections, json, sys
from os.path import dirname, abspath; sys.path.insert(0, dirname(abspath(__file__)))
import michi as W
A, B, K = (json.load(open(f"{W.OUT}/{f}")) for f in ("yomi_a.json", "yomi_b.json", "kai.json")); gy = lambda g: {"頭": 1, "設定": 1, "NOT RUN": None}.get(g, g); go = lambda g: g if g in ("未達", "判定不能") else "付けない"
SEN = {"停止の線": "15", "外の点": "15"}; ran = lambda s: s.split(" ")[0] if s[:5] == "dumax" else "E" if s in ("E'", "𝓔′") else s
koe = lambda r, b: sorted((SEN.get(x["sen"], x["sen"]), x["k"], ran(x["ran"])) for x in r["koe"])
def shurui(k):
    o = {x.split("：")[0] for v in k.values() for x in v}; return "壊れ" if "壊れ" in o else "設定" if "設定" in o else "方式" if "方式" in o else "NaN" if "NaN" in o else "無傷"
JI = collections.defaultdict(list); T = collections.defaultdict(collections.Counter); wa = {}; ma = collections.Counter(); haz = []; kui = []; go_kui = []; fd = collections.defaultdict(collections.Counter)
def su(na, x, y, w, c, n): ma[na] += 1; d = abs(x - y)/abs(w); wa[na] = max(wa.get(na, 0), d); d > 1 and haz.append((c, n, na, x, y, w))
for c, q in K.items():
    a, b = A[c], B[c]; s = shurui(q["katachi"])
    if "ochita" in a or "ochita" in b: print("落ちた", c, a.get("ochita"), b.get("ochita")); T[s]["落ちた"] += 1; continue
    fa, fb = a["hashiri"], b["hashiri"]; assert set(fa) == set(fb) == set(q["katachi"]); df = []
    if c.startswith("b/x_ji_"): JI[tuple(bool(v) for v in (any(r["kirehashi"] for r in fa.values()), any(r["kowareta_no_ji"] for r in fb.values())))].append(c[7:])
    for n in fa:
        x, y = fa[n], fb[n]; T[s]["走り"] += 1; fd[s][x["fuda"]] += 1
        if (x["fuda"], x["gyou"]) != (y["fuda"], gy(y["gyou"])): df.append((n, "札", f"a {x['fuda']}・{x['gyou']}", f"b {y['fuda']}・{y['gyou']}", x["wake"][:3], y["wake"][:3]))
        for l in ("12", "13", "15"):
            p, r = x["sen"].get(l, {}), y["sen"].get(l)
            if p.get("ateru") and p.get("pass") is not None and r is not None and p["pass"] != r["ok"]: df.append((n, "線" + l, p["pass"], r["ok"], x["fuda"], y["fuda"]))
        if koe(x, 0) != koe(y, 1): df.append((n, "超えの並び", [z for z in koe(x, 0) if z not in koe(y, 1)][:3], [z for z in koe(y, 1) if z not in koe(x, 0)][:3], x["fuda"], y["fuda"]))
        k = x.get("kurabe") or {}; v = y.get("atai", {}); h = k.get("haba") or {}; d = y.get("kiroku", {}).get("D")
        fin = lambda *z: all(isinstance(i, (int, float)) for i in z)
        if k.get("E") and v.get("E") and h.get("E") and h["E"] > 0 and fin(*k["E"], *v["E"]): su("𝓔′", *max(zip(k["E"], v["E"]), key=lambda t: abs(t[0] - t[1])), h["E"], c, n)
        if k.get("SK") and h.get("SK") and h["SK"] > 0 and fin(k["SK"][-1], v.get("sumK")): su("ΣK_n", k["SK"][-1], v["sumK"], h["SK"], c, n)
        if fin(x["sen"].get("13", {}).get("worst"), (y["sen"].get("13") or {}).get("worst")): su("偽の速度の最大", x["sen"]["13"]["worst"], y["sen"]["13"]["worst"], 1e-12, c, n)
        if k.get("D_hi") and isinstance(d, dict) and d["D0"] > 0: su("D/D(0)", *max(zip(k["D_hi"], [e/d["D0"] for e in d["D"]]), key=lambda t: abs(t[0] - t[1])), 1e-3, c, n)
        for na, P, Z in (("戻り÷𝓔′(0)", ("戻り", "warE0"), ("modori", "wari_E0")), ("減りの最小", ("減り", "saishou"), ("heri", "saishou")), ("継ぎ目の和÷𝓔′(0)", ("継ぎ目の足しの和 ÷ 𝓔′(0)", "wa"), ("tsugime", "wa_wari_E0")), ("Σe_n", ("残りの和 Σe_n",), ("nokori_no_wa",))):
            p, z = x["kiroku"], y.get("kiroku", {})
            for i in P: p = p.get(i) if isinstance(p, dict) else None
            for i in Z: z = z.get(i) if isinstance(z, dict) else None
            if fin(p, z): su("記録：" + na + "（幅は手で置いた 1e-9 か、相対 1e-9）", p, z, 1e-9*max(1, abs(p)) if na != "Σe_n" else 1e-9*abs(p) + 1e-300, c, n)
    g = (go(a["G7"]["go"]), go(b["kami_no_go"]["G7"])); ha = (a["hajimenai"], b["kami_no_go"]["atarashiku_hajimenai"]); ka = ("kaite_yoi" in a["G7"], any("全部線の内" in t for t in b["kami_no_go"]["bun"])); fu = any(d[1] == "札" for d in df)
    T[s]["場合"] += 1; T[s]["札が割れた場合"] += fu; T[s]["線の内外が割れた場合"] += any(d[1][0] == "線" for d in df); T[s]["超えの並びが割れた場合"] += any(d[1] == "超えの並び" for d in df); T[s]["G7 の語が割れた場合"] += g[0] != g[1]; T[s]["「始めない」が割れた場合"] += ha[0] != ha[1]; T[s]["「全部線の内」が割れた場合"] += ka[0] != ka[1]
    if "machi" in q:
        for n, w in q["machi"].items(): w != fa[n]["fuda"] and print("b の expected と a：", c, n, w, "→", fa[n]["fuda"]); w != fb[n]["fuda"] and print("b の expected と b：", c, n, w, "→", fb[n]["fuda"])
    if df or g[0] != g[1] or ha[0] != ha[1] or ka[0] != ka[1]: kui.append((s, c, q["na"], sorted({x for v in q["katachi"].values() for x in v}), df, g, ha, ka))
for s in T: print(s, dict(T[s]), dict(fd[s]))
print("値（件数・幅で割った最大の差）", {k: (ma[k], f"{wa[k]:.1e}") for k in ma}); print("幅の外", len(haz), haz[:8])
for s, c, na, k, df, g, ha, ka in sorted(kui, key=lambda t: ("無傷", "NaN", "方式", "設定", "壊れ").index(t[0])):
    print(f"--- [{s}] {c} {na} {k} G7 {g}" + (f" 始めない {ha}" if ha[0] != ha[1] else "") + (f" 全部線の内 {ka}" if ka[0] != ka[1] else "")); seen = set()
    for d in df:
        z = str(d[1:4]); print("     同じ形：", d[0], d[1]) if z in seen else print("    ", str(d)[:420]); seen.add(z)
print("壊れた行の字を並べたか（a, b）：", {k: v if k[0] != k[1] else len(v) for k, v in JI.items()})
