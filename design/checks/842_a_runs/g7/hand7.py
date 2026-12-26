import json, hashlib, sys
h = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()[:12]
for d in sys.argv[1:]:
    for r in ("p0", "pl", "ps"):
        L = [json.loads(l) for l in open(f"runs_{d}/{r}/log")]; H = L[0]["head"]; q = [l["rec"] for l in L if "rec" in l and l["rec"]["k"]]; ln = H["lines"]; over = [x["k"] for x in q if any(x["stop"][k] > ln[k] for k in ln)]; assert len(q) == 320 and any(l.get("done") for l in L)
        print(f"| {dict([('1e-3','1000'),('1e-6','1e6')])[d]} | `{r}` | {len(q)} | {max(x['bad_w'] for x in q):g} | {len(over)} | {min(x['ratio'][0] for x in q):.3f}〜{max(x['ratio'][1] for x in q):.3f} | {q[-1]['shift']} | {h(f'runs_{d}/{r}/log')} |")
    D = [json.loads(l) for l in open(f"runs_{d}/D.jsonl")]; print(d, "D lines", len(D), sorted({(x["run"], sum(y["run"] == x["run"] for y in D)) for x in D}), h(f"runs_{d}/D.jsonl"))
