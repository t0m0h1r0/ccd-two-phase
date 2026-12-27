"""Reads the outputs of quad.py by the rows of TABLE 545fe97d, top to bottom, per density ratio. read.py OUTDIR TOOLS_FILE ... ; a tool file must end with 'TOOLS ALL OK'."""
import sys, json, math
O = sys.argv[1]; TOOLS = all(open(f).read().strip().splitlines()[-1] == "TOOLS ALL OK" for f in sys.argv[2:]) and len(sys.argv) > 2
STEPS = lambda M: [1, M//4, M//2, 3*M//4, M]
def Rh(M, tau, v): return math.sqrt(M*max(x["eta"]**2 for x in v)/tau) + M*max(x["m"] + x["qend"] for x in v)
for name, runs in (("100", ("n24", "n36", "n48")), ("1000", ("r1000_24", "r1000_36", "r1000_48"))):
    bad = [] if TOOLS else ["tool rows"]; val = []; print("== density ratio", name)
    for n in runs:
        r = [json.loads(l) for l in open(f"{O}/{n}.jsonl")]; N, M, tau = r[0]["N"], r[0]["M"], r[0]["tau"]; h4 = N**-4.; assert [x["k"] for x in r] == STEPS(M), (n, [x["k"] for x in r]); assert abs(1/r[0]["rho"]*float(name) - 1) < 1e-12
        s4 = [x["s4"] for x in r]; R = Rh(M, tau, s4); mid = r[2]; a, b, d = (Rh(M, tau, [mid[q]]) for q in ("s4", "s8", "d48")); lim = max(R/10, .01*h4)
        num = [x[q][u] for x in r for q in ("s4",) for u in ("eta", "m", "qend")] + [a, b, d, R]
        if not all(map(math.isfinite, num)): bad.append(n + ": not finite")
        if max(max(x["rel"].values()) for x in r) > 1e-8: bad.append(n + ": own residual against the gate")
        if max(x[q]["wsum"] for x in r for q in ("s4", "s8") if q in x) > 1e-12 or max(x[q]["bad_w"] for x in r for q in ("s4", "s8") if q in x) > 0: bad.append(n + ": weights or points outside")
        if abs(a - b) > lim: bad.append(n + ": s = 4 against s = 8")
        val.append((n, N, R/h4)); print(f"{n}: R/h^4 = {R/h4:.4e} (eta part {math.sqrt(M*max(x['eta']**2 for x in s4)/tau)/h4:.3e}, m+q part {M*max(x['m'] + x['qend'] for x in s4)/h4:.3e}) ; k = M/2: s=4 {a/h4:.4e}, s=8 {b/h4:.4e}, |difference| {abs(a - b)/h4:.2e}, of the difference vector {d/h4:.2e}, limit {lim/h4:.2e} ; gate match max rel {max(max(x['rel'].values()) for x in r):.1e}")
        for x in r: print("   k %3d  eta %.3e m %.3e q %.3e | over the gate's: %.1e %.1e %.1e | bad_w %g" % (x["k"], x["s4"]["eta"], x["s4"]["m"], x["s4"]["qend"], *(x["s4"][u]/x["gate"][u] for u in ("eta", "m", "qend")), x["s4"]["bad_w"]))
    print("slopes of R:", ["%.2f" % (math.log(val[i][2]*val[i][1]**-4/(val[i + 1][2]*val[i + 1][1]**-4))/math.log(val[i + 1][1]/val[i][1])) for i in (0, 1)])
    print("WORD:", "row 0 unreadable: " + "; ".join(bad) if bad else "row 1 inside the line (counted steps)" if all(v[2] <= .1 for v in val) else "row 2 over the line: " + ", ".join(f"{v[0]} {v[2]:.3e}" for v in val if v[2] > .1))
