"""pa.py (pillar A): known answers on an assembled configuration, and PA=0 = the present step to the last bit (one step of series T, N = 24). No step is made with the correction on."""
import os, subprocess, sys
import numpy as np, pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def run(cmd, cwd, **env): return subprocess.run(["bash", "-c", f'source "{ROOT}/env.sh" seriesT 24 1; {cmd}'], cwd=cwd, env={**os.environ, **env}, capture_output=True, text=True)

@pytest.mark.parametrize("rho", ["100", "1000"])
def test_known_answers(rho, tmp_path):
    p = run(f'export RHO={rho}; "{sys.executable}" "{ROOT}/tests/pa_tools.py"', tmp_path); assert p.returncode == 0, p.stdout + p.stderr[-2000:]

def test_off_is_the_present_step(tmp_path):
    one = f"{ROOT}/one_step.py"; load = "import sys, runpy, fastA, pa; pa.install(); sys.argv = sys.argv[1:]; runpy.run_path(sys.argv[0], run_name='__main__')"
    a = run(f'"{sys.executable}" "{one}" A 0 a.npz', tmp_path); b = run(f'"{sys.executable}" -c "{load}" "{one}" A 0 b.npz', tmp_path, PA="0"); assert a.returncode == b.returncode == 0, a.stderr[-1500:] + b.stderr[-1500:]
    x, y = np.load(tmp_path/"a.npz"), np.load(tmp_path/"b.npz"); assert sorted(x) == sorted(y)
    for k in x: assert x[k].tobytes() == y[k].tobytes(), k

def test_off_in_the_run_script(tmp_path):
    """the run script with PA=0 against the same script without the switch line: the first step with the stop lines (theorem A setting, N = 24), all saved arrays to the last bit"""
    src = open(f"{ROOT}/setups/pillar_a/tg.py").read(); line = [l for l in src.split("\n") if "import pa; pa.install()" in l]; assert len(line) == 1; (tmp_path/"bare").mkdir()
    for f, s in (("tg.py", src.replace(line[0] + "\n", "")), ("stop.py", open(f"{ROOT}/setups/pillar_a/stop.py").read())): (tmp_path/"bare"/f).write_text(s)
    for d, out in ((f"{ROOT}/setups/pillar_a", "with"), (tmp_path/"bare", "without")):
        p = subprocess.run(["bash", "-c", f'source "{ROOT}/env.sh" theoremA 24 1; export PYTHONPATH="{d}":$PYTHONPATH SHIFT=0 NST=1; "{sys.executable}" "{d}/tg.py" {out}'], cwd=tmp_path, env={**os.environ, "PA": "0"}, capture_output=True, text=True); assert p.returncode == 0, p.stderr[-1500:]
    for f in ("s_000.npz", "s_001.npz", "st_001.npz"):
        x, y = np.load(tmp_path/"with"/f), np.load(tmp_path/"without"/f); assert sorted(x) == sorted(y)
        for k in x: assert x[k].tobytes() == y[k].tobytes(), (f, k)
