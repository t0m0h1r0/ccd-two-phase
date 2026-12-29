"""足した場合（x_）の 2 本の読みを、同じ結果ごとにまとめて出す（割れの無い物も）。python sai_miru.py W"""
import json, sys, collections, re

W = sys.argv[1]
cases = json.load(open(W + "/cases.json"))
A, B = (json.load(open(f"{W}/res_{q}.json")) for q in "ab")
g = collections.OrderedDict()
for c in cases:
    if not c["name"].startswith("x_"):
        continue
    a, b = A[c["dir"]], B[c["dir"]]
    if "reigai" in a or "reigai" in b:
        key = f"例外 a={a.get('reigai')} b={b.get('reigai')}"
    else:
        hs = c["kae"]
        f = sorted({f"{a['runs'][h]['fuda']}|{b['runs'][h]['fuda']}" for h in hs})
        s15 = sorted({f"{a['runs'][h]['sen'].get('15')}|{b['runs'][h]['sen'].get('15')}" for h in hs})
        j = lambda r: f"G7 {r['G7']}({r['riyuu']}) 14 {r['juuyon']}"
        key = f"札 a|b {','.join(f)} ; 線15 {','.join(s15)} ; a: {j(a)} 段 {a['dan2_go']} 頭 {len(a['atama'])} ; b: {j(b)} 頭 {len(b['atama'])}"
    g.setdefault(key, []).append(c["name"][2:])
for k, v in g.items():
    print(f"## {len(v)}: {k}\n  " + " ".join(v))
