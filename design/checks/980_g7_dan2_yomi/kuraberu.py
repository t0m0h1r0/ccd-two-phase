import json, math
import sys; a = json.load(open(sys.argv[1] + "/a.json", encoding="utf-8"))
b = json.load(open(sys.argv[1] + "/b.json", encoding="utf-8"))
zure = []
def onaji(namae, x, y): 
    if x != y: zure.append((namae, str(x)[:80], str(y)[:80]))
def chikai(namae, x, y, haba):
    if x is None or y is None or not abs(x - y) <= haba: zure.append((namae, x, y))
    return 0 if x is None or y is None else abs(x - y)
print("走りの名", sorted(a["hashiri"]) == sorted(b["hashiri"]), len(a["hashiri"]))
onaji("G7", a["G7"]["go"], b["kami_no_go"]["G7"])
onaji("cells", sorted(a["cells_naru"]), sorted(b["cells_ga_0_de_nai"]))
for h in sorted(a["hashiri"]):
    A, B = a["hashiri"][h], b["hashiri"][h]
    for k in ("fuda", "gyou", "wake"): onaji(h + " " + k, A[k], B[k])
    for p, v in A["sen"]["15"]["stop_hi"].items(): chikai(h + " 15 " + p, v, B["sen"]["15"]["stop_saidai_hi"][p], 1e-12)
    onaji(h + " 15 pass", A["sen"]["15"]["pass"], B["sen"]["15"]["ok"])
    onaji(h + " 12 有無", A["sen"]["12"]["ateru"], "12" in B["sen"]); onaji(h + " 12 pass", A["sen"]["12"].get("pass"), B["sen"].get("12", {}).get("ok"))
    E0 = A["kiroku"]["𝓔′(0)"]
    if "12" in B["sen"]: chikai(h + " 12 最大の差", A["sen"]["12"]["sa_max"], B["sen"]["12"]["worst_koe"], 1e-9 * E0)
    print(h, "b の atai の欄", list(B["atai"]), "／koe", len(A["koe"]), len(B["koe"]))
    ae, be = A["kurabe"]["E"], B["atai"]["E"]
    onaji(h + " E の長さ", len(ae), len(be))
    m = max(abs(x - y) for x, y in zip(ae, be)) / E0
    if not m <= 1e-9: zure.append((h + " E", m, 1e-9))
    k = B["kiroku"]
    if "行4" in B["sen"]: chikai(h + " ΣK", A["kiroku"]["ΣK_n"], B["sen"]["行4"]["sumK"], 1e-9 * E0)
    else: onaji(h + " 行4 無し（ΣK）", "行4" in B["sen"], False); print(h, "行4 無し。a ΣK", A["kiroku"].get("ΣK_n"), "b sumK", str(B["atai"]["sumK"])[-40:])
    chikai(h + " 残りの和", A["kiroku"]["残りの和 Σe_n"], k["nokori_no_wa"], 1e-9 * E0)
    if "行3" in B["sen"]: chikai(h + " 滴の動き", A["kiroku"]["滴の動き"], B["sen"]["行3"]["dou"], 1e-9)
    else: print(h, "行3 無し。a 滴の動き", A["kiroku"].get("滴の動き"))
    hasD = isinstance(k.get("D"), dict) and A["kurabe"]["D_hi"] is not None; onaji(h + " D の有無", isinstance(k.get("D"), dict), A["kurabe"]["D_hi"] is not None); d = max(abs(x / k["D"]["D0"] - y) for x, y in zip(k["D"]["D"], A["kurabe"]["D_hi"])) if hasD else 0.0; hasD or print(h, "D は比べる物が無い", str(k.get("D"))[:120])
    if hasD: onaji(h + " D の長さ", len(k["D"]["D"]), len(A["kurabe"]["D_hi"]))
    if not d <= 1e-3: zure.append((h + " D/D0", d, 1e-3))
    ak = A["kiroku"]
    for na, av, bv, haba in (("減り", lambda: ak["減り"]["t = 0・.25・.5・.75・1"], lambda: [k["heri"]["jikoku"][t] for t in ("0.0", "0.25", "0.5", "0.75", "1.0")], 1e-9),
                             ("戻り", lambda: [ak["戻り"]["sa"]], lambda: [k["modori"]["sa"]], 1e-9 * E0),
                             ("継ぎ目", lambda: [ak["継ぎ目の足しの和 ÷ 𝓔′(0)"]["wa"]], lambda: [k["tsugime"]["wa_wari_E0"]], 1e-9),
                             ("速度の差", lambda: [ak["点ごとの速度の差の最大"]["saidai"]], lambda: [k["sokudo_no_sa"]["saidai"]], 1e-12)):
        r = []
        for f in (av, bv):
            try: r.append(f())
            except (KeyError, TypeError): r.append(None)
        if r[0] is None and r[1] is None: print(h, na, "は両方に無い")
        elif r[0] is None or r[1] is None: zure.append((h + " " + na + " 片方だけ", r[0] is not None, r[1] is not None))
        else:
            for x, y in zip(*r): chikai(h + " " + na, x, y, haba)
    print(h, "E の差の最大/E0 %.3g" % m, "D/D0 の差の最大 %.3g" % d, "線15 worst %.4g 線12 %s 行4 %s 行6 %s 行3 %s" % (A["sen"]["15"]["worst"], A["sen"]["12"].get("pass"), B["sen"].get("行4", {}).get("ok"), B["sen"].get("行6", {}).get("ataru"), B["sen"].get("行3", {}).get("ok")), "E0 %.6g E1/E0 %.6g" % (E0, A["kurabe"]["E"][-1] / A["kurabe"]["E"][0]))
print("語・値の食い違い", len(zure))
for z in zure: print(" ", z)
