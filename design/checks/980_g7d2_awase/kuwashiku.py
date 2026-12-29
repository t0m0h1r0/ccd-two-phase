"""指した場合の違う札の訳と、境の場合の当てた走りの札を出す。python kuwashiku.py W"""
import json, sys

W = sys.argv[1]
cases = json.load(open(W + "/cases.json"))
A, B = (json.load(open(f"{W}/res_{q}.json")) for q in "ab")
for c in cases:
    a, b = A[c["dir"]], B[c["dir"]]
    n = c["name"]
    if n in ("b:nashi_joutai_nan", "b:nashi_fail_cells", "b:nashi_cells_chigai", "atama2_onaji_h_36_1", "atama2_Y_betsu_h_36_1"):
        print("##", n, a["G7"], b["G7"])
        for h in a["runs"]:
            x, y = a["runs"][h], b["runs"][h]
            if x["fuda"] != y["fuda"]:
                print(" ", h, "\n    a", x["fuda"], x["wake"][:3], "\n    b", y["fuda"], y["wake"][:3])
    if n.startswith("sk"):
        hs = c["kae"] if not n.startswith("sk3") else ["PS_h_36_1", "PL_h_36_1"]
        t = {h: (a["runs"][h]["fuda"], a["runs"][h]["gyou"], b["runs"][h]["fuda"], b["runs"][h]["gyou"]) for h in hs}
        print(n, " ".join(sorted({f"{v[0]}/{v[1]}={v[2]}/{v[3]}" for v in t.values()})))
