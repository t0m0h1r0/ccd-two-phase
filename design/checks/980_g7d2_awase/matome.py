"""awase.json を、違いの形ごとにまとめて出す。python matome.py awase.json"""
import json, sys, collections

r = json.load(open(sys.argv[1]))
print(r["kazu"], "違いの在る場合", len(r["rows"]))
g = collections.OrderedDict()
for c in r["rows"]:
    if "reigai" in c:
        key = "例外 " + json.dumps(c["reigai"], ensure_ascii=False)[:300]
    else:
        parts = []
        for k, v in c["chigai"].items():
            if k == "fuda":
                parts.append("fuda " + ",".join(sorted({f"a={x['a'] and (x['a']['fuda'], x['a']['gyou'])} b={x['b'] and (x['b']['fuda'], x['b']['gyou'])}" for x in v.values()})))
            elif k in ("gyou", "sen"):
                parts.append(k + " " + ",".join(sorted({f"{h.split(':')[1] if ':' in h else ''}{x}" for h, x in v.items()})))
            else:
                parts.append(f"{k} a={v[0]} b={v[1]}" if k != "han" else f"han 本数 a={len(v[0])} b={len(v[1])}")
        key = " | ".join(parts)
    g.setdefault(key, []).append(f"{c['name']}[{c['wake']}]")
for k, v in g.items():
    print(f"\n## {len(v)} 場合：{k}\n  " + " ".join(v))
