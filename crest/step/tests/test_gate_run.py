"""gate_run.py: the residual gate taken inside the run. Theorem A setting, N = 24, sparse build, first 2 steps: the run is the same to the last bit with and without it, and the quantities are those of the gate script (setups/stop_tau_h4/ts_gate.py) on the saved states. About 2 minutes."""
import json, os, subprocess, sys
import numpy as np, pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); HERE = os.path.join(ROOT, "setups", "stop_tau_h4")
def run(cmd, cwd, rho): return subprocess.run(["bash", "-c", f'source "{ROOT}/env.sh" theoremA 24 1 && export RHO={rho} SHIFT=0 CREST_STEP=sparse CREST_STOP=tau_h4 && {cmd}'], cwd=cwd, capture_output=True, text=True)
flat = lambda x: [w for y in (x.values() if isinstance(x, dict) else x if isinstance(x, list) else [x]) for w in (flat(y) if isinstance(y, (dict, list)) else [y])]

@pytest.mark.parametrize("rho", ["1e2", "1e3"])      # 1e3: the light phase alone hardly holds the strain solve; a first form of it stopped there
def test_gate_inside_the_run(tmp_path, rho):
    s = open(f"{ROOT}/setups/ta_run.py").read(); a, b = "D.setup(); TAU = D.TAU;", "\nfor k in range(M):"; assert s.count(a) == s.count(b) == 1; s = s.replace(b, "\nfor k in range(2):").replace("D.r == 100.", "D.r == float(os.environ['RHO'])")
    (tmp_path/"without.py").write_text(s); (tmp_path/"with_gate.py").write_text(s.replace(a, "D.setup(); import gate_run; gate_run.install(); TAU = D.TAU;"))
    for n in ("without", "with_gate"): p = run(f'"{sys.executable}" {n}.py {n}', tmp_path, rho); assert p.returncode == 0, p.stderr[-2000:]
    for f in ("s_001", "st_001", "s_002", "st_002"):
        x, y = [np.load(tmp_path/d/f"{f}.npz") for d in ("without", "with_gate")]; assert all(x[k].tobytes() == y[k].tobytes() for k in x), f
    p = run(f'export PYTHONPATH="{HERE}:$PYTHONPATH" && "{sys.executable}" "{HERE}/ts_gate.py" with_gate 1 2', tmp_path, rho); assert p.returncode == 0, p.stderr[-2000:]
    G = [q["rec"]["gate"] for q in map(json.loads, open(tmp_path/"with_gate"/"log")) if "gate" in q.get("rec", {})]; R = [json.loads(l) for l in open(tmp_path/"with_gate"/"gate_1_2.jsonl")]; assert len(G) == len(R) == 2
    for g, r in zip(G, R):
        assert sorted(g) == sorted(r)
        for k in r:
            u, v = np.array(flat(g[k]) if isinstance(g[k], list) else [g[k]], float), np.array(flat(r[k]) if isinstance(r[k], list) else [r[k]], float)
            if k in ("q", "m", "eta", "kappa", "s", "st", "area", "omega", "qend"): assert max(u.max(), v.max()) < 1e-13, k      # what the solves leave: round-off in both, not comparable digit by digit
            else: assert np.abs(u/v - 1).max() < 1e-11, k
