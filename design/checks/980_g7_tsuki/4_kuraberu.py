import json, os, sys, collections
W = os.path.dirname(os.path.abspath(__file__)); O = W + "/out/"; A, B, K = (json.load(open(O + f)) for f in ("yomi_a.json", "yomi_b.json", "kai.json"))
gy = lambda g: {"頭": 1, "NOT RUN": None}.get(g, g); dan = lambda f: "未達" if "FAIL" in f else "判定不能" if any(x not in ("達成済み", "条件付き") for x in f) else "条件付き" if "条件付き" in f else "全部線の内"
D1 = ["P0_l_24_1", "PS_l_24_1", "PL_l_24_1", "PSe_l_24_1"]; same = lambda x, y, w: x is not None and y is not None and abs(x - y) <= w
nc = nr = nz = 0; ngo = 0; kui = []; go = []; ma = collections.Counter(); wa = {}; haz = []; km = []; tan = collections.Counter()
def su(na, x, y, w, c, n):
    ma[na] += 1; d = abs(x - y); wa[na] = max(wa.get(na, 0), d / w if w else d)
    if d > w: haz.append((c, n, na, x, y, w))
for c, q in K.items():
    a, b = A[c], B[c]
    if "ochita" in a or "ochita" in b: print("落ちた", c, q["na"], a.get("ochita"), b.get("ochita")); continue
    nc += 1; df = []
    assert set(a["hashiri"]) == set(b["hashiri"])
    for n in a["hashiri"]:
        x, y = a["hashiri"][n], b["hashiri"][n]; nr += 1; tan[x["fuda"]] += 1; ok = (x["fuda"], x["gyou"]) == (y["fuda"], gy(y["gyou"])); nz += ok
        if not ok: df.append((n, x["fuda"], x["gyou"], x["wake"], y["fuda"], y["gyou"], y["wake"]))
        for l in ("12", "13", "15"):                                   # 線の pass
            p = x["sen"].get(l, {}); r = y["sen"].get(l)
            if p.get("ateru") and p.get("pass") is not None and r is not None and p["pass"] != r["ok"] : df.append((n, f"線{l}", p["pass"], x["fuda"], r["ok"], y["fuda"], ""))
        # 値
        k = x.get("kurabe"); v = y.get("atai", {}); h = (k or {}).get("haba") or {}
        if k and k["E"] and v.get("E") and h.get("E"): su("𝓔′", *max(zip(k["E"], v["E"]), key=lambda t: abs(t[0] - t[1])), h["E"], c, n)
        if k and k["SK"] and v.get("sumK") is not None and h.get("SK"): su("ΣK_n", k["SK"][-1], v["sumK"], h["SK"], c, n)
        if k and x["sen"]["13"].get("worst") is not None and y["sen"].get("13"): su("偽の速度の最大", x["sen"]["13"]["worst"], y["sen"]["13"]["worst"], 1e-12, c, n)
        d = y.get("kiroku", {}).get("D")
        if k and k["D_hi"] and isinstance(d, dict) and d["D0"] > 0: su("D/D(0) の列", *max(zip(k["D_hi"], [e / d["D0"] for e in d["D"]]), key=lambda t: abs(t[0] - t[1])), 1e-3, c, n); wa["D(0) の比 − 1"] = max(wa.get("D(0) の比 − 1", 0), abs(x["kiroku"]["D の比の最大"]["D0"] / d["D0"] - 1))
        r, s = x["kiroku"], y.get("kiroku", {})
        def kiro(na, p, z):
            if isinstance(p, str) or isinstance(z, str): ma[na + "（語）"] += 1; (p == z) or km.append((c, n, na, p, z)); return
            if p is None or z is None: return
            ma[na] += 1; e = abs(p - z) / max(abs(p), abs(z), 1e-300); wa[na] = max(wa.get(na, 0), e); e > 1e-6 and km.append((c, n, na, p, z))
        if isinstance(r.get("戻り"), dict) and isinstance(s.get("modori"), dict): kiro("戻り/E0", r["戻り"]["warE0"], s["modori"]["wari_E0"]); kiro("戻り/Ej", r["戻り"]["warEj"], s["modori"]["wari_Ej"])
        if isinstance(r.get("減り"), dict) and isinstance(s.get("heri"), dict): kiro("減りの最小", r["減り"]["saishou"], s["heri"]["saishou"])
        z = r.get("継ぎ目の足しの和 ÷ 𝓔′(0)")
        if isinstance(z, dict) and isinstance(s.get("tsugime"), dict):
            for p, t in ((z["wa"], s["tsugime"]["wa_wari_E0"]), (z["sei_no_wa"], s["tsugime"]["sei_wari_E0"])):
                if isinstance(p, str) or isinstance(t, str): kiro("継ぎ目", p, t)
                else: ma["継ぎ目"] += 1; wa["継ぎ目（÷𝓔′(0) の差）"] = max(wa.get("継ぎ目（÷𝓔′(0) の差）", 0), abs(p - t))
        kiro("Σe_n", r.get("残りの和 Σe_n"), s.get("nokori_no_wa"))
        if isinstance(r.get("点ごとの速度の差の最大"), dict) and isinstance(s.get("sokudo_no_sa"), dict): kiro("速度の差", r["点ごとの速度の差の最大"]["saidai"], s["sokudo_no_sa"]["saidai"])
    g = (a["G7"]["go"], b["kami_no_go"]["G7"]); ngo += g[0] == g[1]
    fa, fb = a["hashiri"], b["hashiri"]; ds = []
    for na, w in (("段1", D1), ("段2", [n for n in fa if n not in D1])):
        if w: x, y = dan([fa[n]["fuda"] for n in w]), dan([fb[n]["fuda"] for n in w]); ds.append((na, x, y)) if x != y else None; assert x == (a["dan_no_go"] if na == "段2" or q["dan"] == 1 else a["dan1_no_go"])
    if "machi" in q:
        for n, w in q["machi"].items():
            if w != fa[n]["fuda"]: print("b の expected と a が違う", c, n, w, fa[n]["fuda"], fa[n]["wake"])
            if w != fb[n]["fuda"]: print("b の expected と b が違う", c, n, w, fb[n]["fuda"], fb[n]["wake"])
    if df or g[0] != g[1] or ds: kui.append((c, q["na"], df, g, ds))
print(f"場合 {nc}：全部一致 {nc - len(kui)}、食い違い {len(kui)}／走り {nr}：札と行の一致 {nz}／G7 の語の一致 {ngo}"); print(dict(tan)); print("値の比べ（件数）", dict(ma)); print("最大の差（幅で割った物、か相対）", {k: f"{v:.2e}" for k, v in wa.items()}); print("幅の外", len(haz), haz[:12]); print("記録の違い", len(km), km[:12])
for c, na, df, g, ds in kui:
    print("---", c, na, "G7", g, ds)
    seen = set()
    for d in df:
        s = str(d[1:3]) + str(d[4:6])
        if s in seen: print("     同じ形：", d[0]); continue
        seen.add(s); print("    ", str(d)[:520])
