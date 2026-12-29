"""2 本の結果を比べる。python awase.py W 出力.json"""
import json, os, sys

W = sys.argv[1]
cases = json.load(open(W + "/cases.json"))
A, B = (json.load(open(f"{W}/res_{q}.json")) for q in "ab")
rows, n = [], dict(cases=len(cases), fuda=0, gyou=0, sen=0, sen_katagawa=0, go=0)
for c in cases:
    a, b = A[c["dir"]], B[c["dir"]]
    if "reigai" in a or "reigai" in b:
        rows.append(dict(c, reigai=dict(a=a.get("reigai"), b=b.get("reigai"))))
        continue
    d = {}
    for h in sorted(set(a["runs"]) | set(b["runs"])):
        x, y = a["runs"].get(h), b["runs"].get(h)
        n["fuda"] += 1
        if x is None or y is None or x["fuda"] != y["fuda"]:
            d.setdefault("fuda", {})[h] = dict(a=x, b=y)
            continue
        if x["gyou"] != y["gyou"]:
            n["gyou"] += 1
            if x["fuda"] != "NOT RUN":
                d.setdefault("gyou", {})[h] = [x["gyou"], y["gyou"], x["fuda"]]
        for s in ("12", "13", "15"):
            p, q = x["sen"].get(s), y["sen"].get(s)
            if p is not None and q is not None:
                n["sen"] += 1
                if p != q:
                    d.setdefault("sen", {})[f"{h}:{s}"] = [p, q, x["fuda"]]
            elif p is not None or q is not None:
                n["sen_katagawa"] += 1
    for k in ("G7", "riyuu", "juuyon", "hajimenai", "tomeru", "han", "atama"):
        n["go"] += 1
        if a[k] != b[k]:
            d[k] = [a[k], b[k]]
    if d:
        rows.append(dict(c, chigai=d))
json.dump(dict(kazu=n, rows=rows), open(sys.argv[2], "w"), ensure_ascii=False, indent=0)
print(n, "違いの在る場合", len(rows))
