import json, math, sys, collections

R = json.load(open(sys.argv[1], encoding="utf-8"))
one, two, comp = collections.Counter(), [], collections.Counter()
for r in R:
    for n, v in r["runs"].items():
        for k, (a, b) in v["nums"].items():
            if (a is None) != (b is None):
                one[k + (" b だけ" if a is None else " a だけ")] += 1
            elif a is not None and not math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-16):
                two.append((r["case"], n, k, a, b))
        al, bl = {x.rstrip("外") for x in v["al"]}, {x.rstrip("外") for x in v["bl"]}
        for x in al & bl:
            comp["両方が当てた線"] += 1
            comp["内外が違う"] += (x in v["al"]) != (x in v["bl"])
        comp["片方だけが当てた線"] += len(al ^ bl)
print("片方だけが出す数", dict(one))
print("両方が出して違う F・傾き", len(two), two[:5])
print(dict(comp))
