"""Read results.json by the lines fixed in prediction.md (commit ec0c9556). Prints the table and the verdict per series."""
import sys, os, json, numpy as np
p = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
D = json.load(open(p)); rows = D["rows"]; NCS = D["meta"]["NCS"]; CT = D["meta"]["CTAU"]
gate = [r for r in rows if r["res"] <= 1e-10 and all(r[f"res1_ctau{c}"] <= 1e-10 for c in CT)]
print(f"rows {len(rows)}, gate passed {len(gate)}; max res {max(max(r['res'], *[r[f'res1_ctau{c}'] for c in CT]) for r in rows):.1e}")
qs = ["A1"] + [f"A2_ctau{c}" for c in CT]
verd = {}
for sh in D["meta"]["SHAPES"]:
    for t in D["meta"]["TIMES"]:
        R = {r["Nc"]: r for r in gate if r["shape"] == sh and r["t"] == t}
        for q in qs:
            ns = [n for n in NCS if n in R]; v = np.array([R[n][q] for n in ns])
            tail = [n for n in (128, 192, 256) if n in R]
            pfit = float(np.polyfit(np.log(tail), np.log([R[n][q] for n in tail]), 1)[0]) if len(tail) == 3 else float("nan")
            sel = [R[n][q] for n in ns if 32 <= n <= 256]; mm = max(sel)/min(sel)
            if pfit >= 0.5: vd = "反例の候補"
            elif pfit <= 0.2 and mm <= 1.5: vd = "合う"
            else: vd = "読めない"
            verd[(sh, t, q)] = vd
            print(f"{sh:8s} t={t:<5} {q:10s} " + " ".join(f"{x:8.4f}" for x in v) + f" | p={pfit:+.3f} max/min={mm:.3f} {vd}")
        # tau linearity
        lin = [R[n][f"A2_ctau{CT[0]}"]/R[n][f"A2_ctau{CT[1]}"] for n in NCS if n in R and n >= 32]
        ok = all(0.9 <= x <= 1.1 for x in lin)
        print(f"{sh:8s} t={t:<5} A2(ct=1)/A2(ct=.25) N_c>=32: {min(lin):.4f}..{max(lin):.4f} {'線形' if ok else '読めない'}")
        if not ok:
            for q in qs[1:]: verd[(sh, t, q)] = "読めない"
print("svmin/svmax:", " ".join(f"{n}:{np.mean([r['svmin_rel'] for r in rows if r['Nc'] == n]):.1e}" for n in NCS))
print("|X'| max/min (worst):", f"{max(r['span_ratio'] for r in rows):.3f}")
vs = list(verd.values())
print("総合:", "反例の候補あり" if "反例の候補" in vs else ("全て合う" if all(v == "合う" for v in vs) else "読めない系列あり"), {k: vs.count(k) for k in set(vs)})
