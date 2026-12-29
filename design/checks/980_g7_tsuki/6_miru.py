import json, os
O = os.path.dirname(os.path.abspath(__file__)) + "/out/"; A, B, K = (json.load(open(O + f)) for f in ("yomi_a.json", "yomi_b.json", "kai.json"))
for c, q in K.items():
    if q.get("D_nise") or "行 3" in q["na"] or c in ("b/yokogiranai", "b/yokogiru_25", "b/x_yokogiranai_nashi_dake_kioku"): print(c, q["na"], {n: (h["fuda"], B[c]["hashiri"][n]["fuda"]) for n, h in A[c]["hashiri"].items() if h["fuda"] != "達成済み" or B[c]["hashiri"][n]["fuda"] != "達成済み"})
p = lambda *x: print(json.dumps(x, ensure_ascii=False)); P = "PS_l_24_1"
h = A["b/x_dx_4_sen12_soto"]["hashiri"][P]; p("a 隠れた線12", h["P_toukatsu_he"], h["chuui"]); p("b", B["b/x_dx_4_sen12_soto"]["hashiri"][P]["sen"]["12"]["ok"], B["b/x_dx_4_sen12_soto"]["kami_no_go"]); p("b died", B["b/died"]["kami_no_go"]); p("a P0 dumax 欠け", A["b/x_nashi_dumaxL_kake"]["hashiri"][P]["kiroku"]["点ごとの速度の差の最大"])
