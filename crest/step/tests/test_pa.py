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
