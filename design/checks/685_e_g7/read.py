"""E: reading of the disturbance runs (fixed table qa/685-time-table 685_e_g7/DRAFT.md, form 405144c3): read.py RUNSDIR"""
import sys, json, math, hashlib
d = sys.argv[1]; raw = open(d + "/D.jsonl", "rb").read(); print("D.jsonl sha256 head", hashlib.sha256(raw).hexdigest()[:12])
R = [json.loads(l) for l in raw.decode().splitlines()]
def verdict(s): return "超える" if any(v > s[0]*(1 + 1e-3) for v in s) else "超えない"
bad = 0
for p in ("p0", "pl", "ps"):
    L = [json.loads(l) for l in open(f"{d}/{p}/log")]; rec = [x["rec"] for x in L if "rec" in x and x["rec"]["k"] > 0]; li = L[0]["head"]["lines"]; print("rho", L[0]["head"]["rho"], "CQ", L[0]["head"]["CQ"], "eps", L[0]["head"]["eps"]); end = [x for x in L if "done" in x or "stopped" in x]
    over = sum(r["stop"][k] > li[k]*(1 + 1e-9) for r in rec for k in li)
    print(f"gate {p}: steps {len(rec)} done {end[-1].get('done') if end else None} bad_w {max(r['bad_w'] for r in rec)} ratio [{min(r['ratio'][0] for r in rec):.4f}, {max(r['ratio'][1] for r in rec):.4f}] over-line {over}")
for run in ("pl", "ps"):
    q = [x for x in R if x["run"] == run]; assert [x["k"] for x in q] == list(range(321)), "steps missing"
    s = [x["D"] for x in q]; assert all(map(math.isfinite, s)) and s[0] > 0
    hi, lo = list(s), list(s); hi[100] = 1.002*s[0]; lo[100] = 1.0005*s[0]
    print(f"{run}: control 1.002 -> {verdict(hi)} | control 1.0005 -> {verdict(lo)}")
    m = max(range(321), key=lambda k: s[k]); first = next((k for k in range(321) if s[k] > s[0]*1.001), None)
    print(f"{run}: D0 {s[0]:.6e}  max D/D0 {s[m]/s[0]:.6f} at k={m}  first k over 1.001: {first}  end D/D0 {s[-1]/s[0]:.6e}  verdict {verdict(s)}")
    print(f"   record: max dumax {max(x['dumax'] for x in q):.3e} (start {q[0]['dumax']:.3e}, end {q[-1]['dumax']:.3e}); max dcurve {max(x['dcurve'] for x in q):.3e}; surf/D0 max {max(abs(x['surf']) for x in q)/s[0]:.3e}; kinetic L,H at end/D0 {q[-1]['kin']['L']/s[0]:.3e} {q[-1]['kin']['H']/s[0]:.3e}")
