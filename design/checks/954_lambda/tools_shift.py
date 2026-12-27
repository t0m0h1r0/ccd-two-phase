"""One tool row for the second placement (how the shift is built), on a NON-ticket circle and grid; no eigenvalue. Also: the new count.py still refuses without lines.json.
tools_shift.py NAME  ->  out/tools_shift.json"""
import os, sys, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import prob
N = 30; E = prob.load(N); np = E["np"]; R = E["R"]
c = {s: prob.circle(E, prob.centre(N, s, (.5, .5)), .3) for s in (0.0, 0.5, 1.0)}
cut = {s: set((int(i), int(k)) for i, k in R.cell_points(R.Curve(c[s], N), 8, 6, 55, 16)[1]) for s in c}
moved = float(np.abs(c[0.5] - c[0.0] - (.5/N)*(1 + 1j)).max()); whole = cut[1.0] == {((i + 1) % N, (k + 1) % N) for i, k in cut[0.0]}; half_differs = cut[0.5] != cut[0.0]
rows = [dict(name="shift: half = every control point moved by (h/2, h/2); one whole cell moves the cut cells by (1,1); half a cell changes the cut set", ok=moved < 1e-15 and whole and half_differs,
             moved_error=moved, whole_cell=whole, half_changes_cut=half_differs, cut_cells={str(s): len(v) for s, v in cut.items()}, threads=E["threads"])]
if not os.path.exists(HERE + "/lines.json"):
    p = subprocess.run([sys.executable, "-B", "-I", HERE + "/count.py", "48", sys.argv[-1]], capture_output=True, text=True)
    rows.append(dict(name="(row of tools.py again, count.py changed) count.py without lines.json: stops", ok=p.returncode != 0 and "STOP(lines)" in p.stderr, said=p.stderr.strip()[-120:]))
os.makedirs(HERE + "/out", exist_ok=True); json.dump(rows, open(HERE + "/out/tools_shift.json", "w"), indent=1)
for r in rows: print("OK" if r["ok"] else "NG", json.dumps(r))
