"""Reading of the density-ratio-1e6 disturbance runs (fixed A2, A6, A9, A11 of 842_ran1e6.md).
read_mine.py MAKER_D.jsonl MINE1.jsonl [MINE2.jsonl ...] [--runs pl ps] [--last 320]
Opens the D column once. Words only from the rules; the gate / tool rows are read by gate.py and my tool rows."""
import sys, json, math, hashlib
a = sys.argv[1:]; runs = ["pl", "ps"]; last = 320
if "--runs" in a: i = a.index("--runs"); runs = a[i + 1:i + 3]; del a[i:i + 3]
if "--last" in a: i = a.index("--last"); last = int(a[i + 1]); del a[i:i + 2]
mk, mine = a[0], a[1:]
LINE = 1 + 1e-3
over = lambda s: [k for k, v in enumerate(s) if v > s[0]*LINE]
verdict = lambda s: "超える" if over(s) else "超えない"
def col(rows, run):
    q = sorted((x for x in rows if x["run"] == run), key=lambda x: x["k"]); assert [x["k"] for x in q] == list(range(last + 1)), f"{run}: steps missing or duplicated ({len(q)})"; return q
def load(files): return [json.loads(l) for f in files for l in open(f)]
M = load([mk]); Y = load(mine); print("maker D.jsonl sha256 head", hashlib.sha256(open(mk, "rb").read()).hexdigest()[:12], "| mine files", [f.split("/")[-1] for f in mine])
bad = []; word = {}
for run in runs:
    qm, qy = col(M, run), col(Y, run); sm, sy = [x["D"] for x in qm], [x["D"] for x in qy]
    assert all(map(math.isfinite, sm + sy)) and sm[0] > 0 and sy[0] > 0
    # A6 controls on both columns: flat column and the recorded column clipped at 1.0005 D0
    for nm, s in (("maker", sm), ("mine", sy)):
        for form, base in (("flat", [s[0]]*(last + 1)), ("clipped", [min(v, 1.0005*s[0]) if i else v for i, v in enumerate(s)])):
            for k in (1, 100, last):
                hi = list(base); hi[k] = 1.002*s[0]; lo = list(base); lo[k] = 1.0005*s[0]; r1, r2 = verdict(hi), verdict(lo); ok = r1 == "超える" and r2 == "超えない"
                if not ok: bad.append(f"control {run} {nm} {form} k={k}: 1.002->{r1}, 1.0005->{r2}")
    print(f"{run}: controls (flat/clipped x k=1,100,{last} x 2 columns) {'ALL AS EXPECTED' if not [b for b in bad if b.startswith('control ' + run)] else 'FAIL'}")
    diff = max(abs(x - y) for x, y in zip(sm, sy)); dk = max(range(last + 1), key=lambda k: abs(sm[k] - sy[k]))
    mx = lambda s: max(range(last + 1), key=lambda k: s[k]); km, ky = mx(sm), mx(sy)
    agree = diff <= 1e-4*sm[0] and verdict(sm) == verdict(sy) and abs(sm[km]/sm[0] - sy[ky]/sy[0]) <= 1e-4
    print(f"{run}: D0 maker {sm[0]:.9e} mine {sy[0]:.9e}; max|D'-D| {diff:.3e} = {diff/sm[0]:.3e} D0 at k={dk}; agreement rule A9: {'ok' if agree else 'NO'}")
    if not agree: bad.append(f"A9 {run}")
    for nm, s, q in (("maker", sm, qm), ("mine", sy, qy)):
        k = mx(s); ov = over(s); print(f"   {nm}: max D/D0 {s[k]/s[0]:.9f} at k={k}; first k over 1.001: {ov[0] if ov else None}; number of steps over {len(ov)}; end D/D0 {s[-1]/s[0]:.6e}; min D/D0 {min(s)/s[0]:.6e} at k={min(range(last+1), key=lambda i: s[i])}; verdict {verdict(s)}")
        print(f"      record: max dumax {max(x['dumax'] for x in q):.3e} (start {q[0]['dumax']:.3e}, end {q[-1]['dumax']:.3e}); max dcurve {max(x['dcurve'] for x in q):.3e}; |surf|/D0 max {max(abs(x['surf']) for x in q)/s[0]:.3e}; kinetic L,H at end/D0 {q[-1]['kin']['L']/s[0]:.3e} {q[-1]['kin']['H']/s[0]:.3e}; kinetic L,H at 0 /D0 {q[0]['kin']['L']/s[0]:.3e} {q[0]['kin']['H']/s[0]:.3e}")
    word[run] = (verdict(sm), verdict(sy), sm[km]/sm[0], km)
print("bad:", bad)
if bad: print("WORD: 読めない"); sys.exit(1)
print("WORD:", {r: w for r, w in word.items()})
