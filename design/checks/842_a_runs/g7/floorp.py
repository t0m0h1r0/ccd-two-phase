"""verdict of the added row (E dc464ac1): floorp.py FLOORDIR PAIRDIR"""
import sys, json; f, d = sys.argv[1:3]; S = {q["run"]: q["D"] for q in map(json.loads, open(f + "/start.jsonl")) if q["k"] == 0}; bad = 0
for p in "LS": F = [json.loads(l) for l in open(f"{d}/pair_{p}.jsonl")]; assert [q["k"] for q in F] == list(range(65)); m = max(F, key=lambda q: abs(q["D"])); lim = 1e-4*S[p.lower() + "0"]; ok = 0 < abs(m["D"]) <= lim; bad += not ok; print(f"P-{p}: largest |D| of the pair {abs(m['D']):.3e} at step {m['k']}, line {lim:.3e}: {'ok' if ok else 'NO'}" + ("" if m["D"] else " (the two runs are the same: nothing is tested)"))
sys.exit(bad > 0)
