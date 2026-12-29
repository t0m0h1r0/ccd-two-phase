"""kekka.json（awase_s48.py の出力）を、場合ごとの 1 行の表にする。hyou_s48.py <kekka.json> <kekka.tsv>"""
import json, sys, collections
q = json.load(open(sys.argv[1], encoding="utf-8")); g = lambda v: "-" if v is None else str(v); o = [["場合", "形", "切り"] + [f"{k} {x}" for k in "ab" for x in ("行", "語", "線5", "線8")]]
for na, v in q["baai"].items():
    for f, x in v.items(): o.append([na, f, x.get("kiri", "差し替え")] + [g(y) for k in "ab" for y in (x[k]["row"], x[k]["word"], x[k]["sen"]["5"], x[k]["sen"]["8"])])
open(sys.argv[2], "w", encoding="utf-8").write("".join("\t".join(r) + "\n" for r in o)); print(len(o) - 1, collections.Counter((r[1], r[2]) for r in o[1:]))
