"""線の内外が片方の台本だけに出た所を、(出た側, 線, 札) で数える。python katagawa.py W"""
import json, sys, collections

W = sys.argv[1]
A, B = (json.load(open(f"{W}/res_{q}.json")) for q in "ab")
g = collections.Counter()
for d, a in A.items():
    for h, x in a["runs"].items():
        y = B[d]["runs"][h]
        for s in ("12", "13", "15"):
            p, q = x["sen"].get(s), y["sen"].get(s)
            if (p is None) != (q is None):
                g[("a" if q is None else "b", s, x["fuda"], y["fuda"], str(p if q is None else q))] += 1
for k, v in sorted(g.items()):
    print("出た側 %s 線 %s 札 a=%s b=%s 値 %s：" % k, v)
