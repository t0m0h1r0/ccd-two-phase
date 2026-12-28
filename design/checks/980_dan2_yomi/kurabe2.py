import json, math
a, b = json.load(open("out2_a.json")), json.load(open("out2_b.json"))
print("top a", sorted(a), "top b", sorted(b))
print("runs a", sorted(a["runs"]), "\nruns b", sorted(b["runs"]))
for k in sorted(set(a) | set(b)):
    if k not in ("runs", "inputs"):
        print("A." + k, json.dumps(a.get(k), ensure_ascii=False))
        print("B." + k, json.dumps(b.get(k), ensure_ascii=False))
bad, big = [], {}
for r in sorted(set(a["runs"]) | set(b["runs"])):
    x, y = a["runs"].get(r, {}), b["runs"].get(r, {})
    for f in ("status", "hyou_ok", "complete", "row", "word"):
        if x.get(f) != y.get(f):
            bad.append((r, f, x.get(f), y.get(f)))
    for n in sorted(set(x.get("lines", {})) | set(y.get("lines", {}))):
        p, q = x.get("lines", {}).get(n, {}), y.get("lines", {}).get(n, {})
        if p.get("pass") != q.get("pass"):
            bad.append((r, "line" + n, p, q))
        elif p.get("worst") is not None and q.get("worst") is not None:
            big[n] = max(big.get(n, 0), abs(p["worst"] - q["worst"]) / max(abs(p["worst"]), abs(q["worst"]), 1e-300))
print("mismatch", bad)
print("max rel diff of worst", big)
for r, x in sorted(a["runs"].items()):
    m = x.get("mado", {})
    print(r, x.get("status"), x.get("row"), x.get("word"), {n: v["pass"] for n, v in x.get("lines", {}).items() if v["pass"] is not None},
          "w7 %.4g w8 %.4g" % (x["lines"]["7"]["worst"], x["lines"]["8"]["worst"]) if x.get("lines", {}).get("7", {}).get("worst") is not None else "",
          {k: m.get(k) for k in ("state", "katamuki_24_36", "u36_wari_F")}, "u/BN", x.get("u_wari_BN"), "back/front", x.get("kouhan_wari_zenhan"))
