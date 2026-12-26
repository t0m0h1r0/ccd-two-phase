"""setups/stop_tau_h4: the scripts of the runs with the stop lines tau h^4 are the ones of the record (MANIFEST.json), and the first step (theorem A setting, N = 24, density ratio 100) reproduces the kept one with every stop line reached. About 1 minute. Needs requirements/cpu.lock only."""
import hashlib, json, os, re, subprocess, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); HERE = os.path.join(ROOT, "setups", "stop_tau_h4")

def test_manifest():
    man = json.load(open(os.path.join(HERE, "MANIFEST.json"))); assert sorted(man) == sorted(f for f in os.listdir(HERE) if f.endswith(".py"))
    for f, m in man.items():
        s = open(os.path.join(HERE, f)).read(); assert hashlib.sha256(s.encode()).hexdigest() == m["sha256_copy"], f
        assert not re.search(r"[\"']/[a-z]+/", s) and (m["changed_lines"] or m["sha256_copy"] == m["sha256_used"]), f

def test_first_step(tmp_path):
    s = open(os.path.join(HERE, "ts.py")).read(); a = "for k in range(M):\n    stop.LOG.clear()"; assert s.count(a) == 1; (tmp_path/"ts.py").write_text(s.replace(a, a.replace("range(M)", "range(1)")))      # one step instead of all; nothing else is changed
    run = lambda c: subprocess.run(["bash", "-c", f'source "{ROOT}/env.sh" theoremA 24 1 && export PYTHONPATH="{HERE}:$PYTHONPATH" SHIFT=0 && {c}'], cwd=tmp_path, capture_output=True, text=True)
    p = run(f'"{sys.executable}" ts.py out'); assert p.returncode == 0, p.stderr[-2000:]
    L = [json.loads(l) for l in open(tmp_path/"out"/"log")]; r = next(q["rec"] for q in L if q.get("rec", {}).get("k") == 1); lines = next(q["lines"] for q in L if "lines" in q); ref = json.load(open(os.path.join(HERE, "ref_24.json"))); c = np.load(tmp_path/"out"/"s_001.npz")["c1"]
    assert np.abs(c - (np.array(ref["c_real"]) + 1j*np.array(ref["c_imag"]))).max() <= 1e-12
    for k in ("E", "mass_L", "mass_H"): assert abs(r[k]/ref[k] - 1) <= 1e-11, k
    assert all(r["stop"][k] <= v for k, v in lines.items()) and sorted(lines) == ["curve", "map", "solve", "theta"]
    p = run(f'"{sys.executable}" "{HERE}/ts_gate.py" out 1'); assert p.returncode == 0, p.stderr[-2000:]
    g = json.loads(open(tmp_path/"out"/"gate_1.jsonl").read()); assert g["k"] == 1 and all(np.isfinite(g[k]) for k in ("grad", "eta", "q", "m"))
