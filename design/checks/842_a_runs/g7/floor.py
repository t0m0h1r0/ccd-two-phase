"""verdict of the floor row: floor.py DIR"""
import sys, json; d = sys.argv[1]; F = [json.loads(l) for l in open(d + "/floor.jsonl")]; S = {q["run"]: q["D"] for q in map(json.loads, open(d + "/start.jsonl")) if q["k"] == 0}; assert [q["k"] for q in F] == list(range(65)) and sorted(S) == ["l0", "s0"]
m = max(F, key=lambda q: abs(q["D"])); lim = 1e-4*min(S.values()); ok = abs(m["D"]) <= lim; print(f"D(0): L {S['l0']:.3e}, S {S['s0']:.3e}; largest |D| of the pair {abs(m['D']):.3e} at step {m['k']}, line {lim:.3e}: {'ok' if ok else 'NO'}"); sys.exit(not ok)
