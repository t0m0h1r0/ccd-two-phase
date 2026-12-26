"""gate and tool-row checks of the 1e6 disturbance runs (fixed A2-A7). gate.py RUNSDIR FLOORDIR PAIRDIR  -- reads logs and tool-row files only; the D column is not opened."""
import sys, json, numpy as np
rd, fd, pd_ = sys.argv[1:4]; bad = []
for p in ("p0", "pl", "ps"):
    L = [json.loads(l) for l in open(f"{rd}/{p}/log")]; li = L[0]["head"]["lines"]; rec = [x["rec"] for x in L if "rec" in x and x["rec"]["k"] > 0]
    done = any(x.get("done") for x in L); stopped = [x for x in L if "stopped" in x]
    ks = [r["k"] for r in rec]; full = ks == list(range(1, 321))
    bw = max(r["bad_w"] for r in rec)
    over = {k: [r["k"] for r in rec if k in r["stop"] and r["stop"][k] > li[k]*(1 + 1e-9)] for k in li}
    miss = {k: sum(k not in r["stop"] for r in rec) for k in li}
    rmin = min(r["ratio"][0] for r in rec); rmax = max(r["ratio"][1] for r in rec); rok = 2.346 <= rmin and rmax <= 3.066
    ok = done and full and bw == 0 and all(not v for v in over.values()) and rok and not stopped
    print(f"{p}: done {done} steps {len(rec)} full {full} stopped {stopped} bad_w max {bw} over-line {{{', '.join(f'{k}:{len(v)}' for k, v in over.items())}}} missing-key {miss} ratio [{rmin:.4f}, {rmax:.4f}] in-interval {rok} -> {'GATE OK' if ok else 'GATE FAIL'}")
    print(f"   stop-line keys in records: {sorted(set(k for r in rec for k in r['stop']))}; area drift max {max(abs(r['area']) for r in rec):.2e}; shift end {rec[-1]['shift']}; its max {max(r['its'] if not isinstance(r['its'], dict) else max(r['its'].values()) for r in rec) if rec else None}")
    bad += [] if ok else [p]
print("gate fails:", bad)
# tool row 1
F = [json.loads(l) for l in open(fd + "/floor.jsonl")]; S = {q["run"]: q["D"] for q in map(json.loads, open(fd + "/start.jsonl")) if q["k"] == 0}
assert [q["k"] for q in F] == list(range(65)) and sorted(S) == ["l0", "s0"]
m = max(abs(q["D"]) for q in F); lim = 1e-4*min(S.values()); print(f"row1 (eps=0 pair z10/z100): D0 L {S['l0']:.6e} S {S['s0']:.6e}; max|D| {m:.3e}; line {lim:.3e}; {'ok' if m <= lim else 'NO'}; all D exactly 0: {m == 0}")
# row 2
for P in "LS":
    Q = [json.loads(l) for l in open(f"{pd_}/pair_{P}.jsonl")]; assert [q["k"] for q in Q] == list(range(65)); mx = max(Q, key=lambda q: abs(q["D"])); lim = 1e-4*S[P.lower() + "0"]
    ident = []; dy = 0.; dc = 0.
    for k in range(65):
        a, b = np.load(f"{pd_}/{P}10/s_{k:03d}.npz"), np.load(f"{pd_}/{P}10d/s_{k:03d}.npz"); ident.append(np.array_equal(a["c1"], b["c1"]) and np.array_equal(a["y1"], b["y1"])); dy = max(dy, float(np.abs(a["y1"] - b["y1"]).max())); dc = max(dc, float(np.abs(a["c1"] - b["c1"]).max()))
    import os; fa, fb = (f"{pd_}/{P}10{s}.g7.env.json" for s in ("", "d")); va = json.load(open(fa))["values"] if os.path.exists(fa) else None; vb = json.load(open(fb))["values"]; diff = {k: (va[k], vb[k]) for k in va if va[k] != vb.get(k)} if va else "no env.json for the plain run; DEEP of the deep run = " + str(vb["DEEP"]) + ", CQ " + vb["CQ"] + ", NTH " + vb["NTH"]
    ok = 0 < abs(mx["D"]) <= lim and not all(ident)
    print(f"row2 P-{P}: max|D| {abs(mx['D']):.3e} at k={mx['k']}, line {lim:.3e}; states bit-identical at {sum(ident)}/65 steps; max|dy| {dy:.2e} max|dc| {dc:.2e}; env differences {diff}; D0 {S[P.lower()+'0']:.6e} -> {'ok' if ok else 'NO'}")
    L10 = [json.loads(l) for l in open(f"{pd_}/{P}10/log")]; L10d = [json.loads(l) for l in open(f"{pd_}/{P}10d/log")]
    print(f"   done flags {any(x.get('done') for x in L10)} {any(x.get('done') for x in L10d)}; start max|u'|/|U| (dmax at k=0) {L10[1]['rec']['dmax']:.6e}; head pert {L10[0]['head']['pert']} eps {L10[0]['head']['eps']} amp {L10[0]['head']['amp']:.6e} steps {L10[0]['head']['steps']} CQ {L10[0]['head']['CQ']}")
