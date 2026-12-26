"""E: cmp4.py DIR N STEPS -> line 4' (new version, after values) of 757_e_gate/LINES.md. Lines 1-3 and 6 stay with cmp.py."""
import sys, os, json, math, glob
d, N, M = sys.argv[1].rstrip("/"), int(sys.argv[2]), int(sys.argv[3]); h = 1/N; tau = .075/M
assert os.path.basename(d) in ("n24_r1000", "n48_r1000", "k24_1000", "f48_1000"), "line 4' is applied only to the unopened sets"
G = {q["rec"]["k"]: q["rec"]["gate"] for q in map(json.loads, open(d + "/with_gate/log")) if "gate" in q.get("rec", {})}
R = {r["k"]: r for f in glob.glob(d + "/with_gate/gate*.jsonl") for r in map(json.loads, open(f))}
assert sorted(G) == sorted(R) == list(range(1, M + 1)), ("steps missing", len(G), len(R))
assert json.loads(open(d + "/with_gate/log").readline())["head"]["r"] == 1000.0, "density ratio must be 1000"
def parts(x):
    g = [x[k] for k in range(1, M + 1)]; u = tau*h**4
    det = sum(v["area"] + sum(v["omega"]) + sum(v["gap"])*u for v in g)
    rnd = math.sqrt(sum(v["eta"]**2 for v in g)/tau) + sum(v["m"] + v["qend"] + v["s"] + v["st"] + sum(v["kappa"])*(1 + tau*h**-1.5) for v in g)
    return det/h**4, (det + rnd)/h**4
(ad, a), (bd, b) = parts(G), parts(R)
assert all(map(math.isfinite, (ad, a, bd, b))) and bd > 0, "not readable"
ok_a = abs(ad/bd - 1) <= 1e-6; ok_b = (a <= .1) == (b <= .1) and abs(a - b) <= 1e-7
print("4'a: deterministic R/h4 in-run %.12e gate %.12e rel %.1e | %s" % (ad, bd, abs(ad/bd - 1), "ok" if ok_a else "OVER"))
print("4'b: R/h4 in-run %.12e gate %.12e diff %.1e pass %s %s | %s" % (a, b, abs(a - b), a <= .1, b <= .1, "ok" if ok_b else "OVER"))
sys.exit(0 if ok_a and ok_b else 1)
