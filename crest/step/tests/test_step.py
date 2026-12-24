"""The copies are the ones of MANIFEST.json, and one step of series T (N = 24, start; about 2 minutes) reproduces the kept curve with the research scripts and with the improved Python. Needs requirements/cpu.lock only (no Numba)."""
import hashlib, json, os, re, subprocess, sys
import numpy as np, pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def test_manifest():
    man = json.load(open(os.path.join(ROOT, "MANIFEST.json")))
    for f, m in man.items():
        s = open(os.path.join(ROOT, f)).read()
        assert hashlib.sha256(s.encode()).hexdigest() == m["sha256_copy"], f
        assert not re.search(r"[\"']/[a-z]+/", s) and (m["changed_lines"] or m["sha256_copy"] == m["sha256_used"]), f

@pytest.mark.parametrize("mode", ["old", "A"])
def test_one_step(mode, tmp_path):
    out = tmp_path / "s.npz"
    subprocess.run(["bash", "-c", f'source "{ROOT}/env.sh" seriesT 24 1 && exec "{sys.executable}" "{ROOT}/one_step.py" {mode} 0 "{out}"'], check=True, cwd=tmp_path)
    x = np.load(out)
    r = json.load(open(os.path.join(ROOT, "tests", "ref_24.json")))["start"]
    c = np.array(r["c_real"]) + 1j*np.array(r["c_imag"])
    assert np.abs(x["c"] - c).max()/.25 <= 1e-13                       # line of #729 for one step
    assert np.allclose(x["mass2"], r["mass2"], rtol=1e-11, atol=0)
    assert int(x["ndof"]) == r["ndof"] and np.abs(x["its"] - np.array(r["iterations"])).max() <= 1
