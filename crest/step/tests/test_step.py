"""The copies are the ones of MANIFEST.json; one step of series T (N = 24, start; every build, about 3 minutes together, with the former stop lines) reproduces the kept curve within the line of #729; the default build keeps every diagnostic column, asks for nothing beyond requirements/cpu.lock, and stops when the constraint rows lose their rank."""
import hashlib, json, math, os, re, subprocess, sys
import numpy as np, pytest
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def run(cmd, cwd, **env):
    return subprocess.run(["bash", "-c", f'source "{ROOT}/env.sh" seriesT 24 1 && {cmd}'], cwd=cwd, env={**os.environ, **env}, capture_output=True, text=True)

def test_manifest():
    man = json.load(open(os.path.join(ROOT, "MANIFEST.json")))
    for f, m in man.items():
        s = open(os.path.join(ROOT, f)).read()
        assert hashlib.sha256(s.encode()).hexdigest() == m["sha256_copy"], f
        assert not re.search(r"[\"']/[a-z]+/", s) and (m["changed_lines"] or m["sha256_copy"] == m["sha256_used"]), f

@pytest.mark.parametrize("build", ["sparse", "blocks", "dense", "old"])
def test_one_step(build, tmp_path):
    out = tmp_path / "s.npz"
    p = run(f'exec "{sys.executable}" "{ROOT}/one_step.py" {build} 0 "{out}"', tmp_path, CREST_STOP="fixed"); assert p.returncode == 0, p.stderr[-2000:]
    x = np.load(out)
    r = json.load(open(os.path.join(ROOT, "tests", "ref_24.json")))["start"]
    c = np.array(r["c_real"]) + 1j*np.array(r["c_imag"])
    assert np.abs(x["c"] - c).max()/.25 <= 1e-13                       # line of #729 for one step
    assert np.allclose(x["mass2"], r["mass2"], rtol=1e-11, atol=0)
    assert int(x["ndof"]) == r["ndof"] and np.abs(x["its"] - np.array(r["iterations"])).max() <= 1

def test_stop_lines(tmp_path):
    """The lines proportional to tau h^4 (the default): sparse and dense agree, the curve is the one of the former lines, and a line out of reach stops the run."""
    x = {}
    for b, s in (("sparse", "tau_h4"), ("dense", "tau_h4"), ("sparse", "fixed")):
        p = run(f'exec "{sys.executable}" "{ROOT}/one_step.py" {b} 0 "{tmp_path}/{b}_{s}.npz"', tmp_path, CREST_STOP=s); assert p.returncode == 0, p.stderr[-2000:]
        x[b, s] = np.load(tmp_path/f"{b}_{s}.npz")
    a, d, f = x["sparse", "tau_h4"], x["dense", "tau_h4"], x["sparse", "fixed"]; line = .01*.1/32/24**4
    assert np.abs(a["c"] - d["c"]).max()/.25 <= 1e-13 and np.allclose(a["mass2"], d["mass2"], rtol=1e-11, atol=0) and (a["its"] == d["its"]).all() and max(a["q"]) <= line
    assert np.abs(a["c"] - f["c"]).max()/.25 <= 1e-13 and np.allclose(a["mass2"], f["mass2"], rtol=100*line, atol=0)
    (tmp_path/"far.py").write_text(f"import runpy, sys, version; version.load('sparse'); import stop_lines; stop_lines.CQ = 1e-9; sys.argv = ['one_step.py', 'sparse', '0', 'x.npz']; runpy.run_path({ROOT!r} + '/one_step.py', run_name='__main__')")
    p = run(f'exec "{sys.executable}" "{tmp_path}/far.py"', tmp_path); assert p.returncode != 0 and "stop line not reached" in p.stderr

def numbers(d, p=""):
    for k, v in (d.items() if isinstance(d, dict) else enumerate(d)):
        if isinstance(v, (dict, list)): yield from numbers(v, f"{p}{k}.")
        elif isinstance(v, (int, float)): yield f"{p}{k}", v

def test_every_column_is_kept(tmp_path):
    rec = {}
    for b in ("sparse", "dense"):
        p = run(f'exec "{sys.executable}" "{ROOT}/version.py"', tmp_path, CREST_STEP=b, NST="1", TAG=str(tmp_path/b)); assert p.returncode == 0, p.stderr[-2000:]
        rec[b] = dict(numbers([json.loads(l)["rec"] for l in p.stdout.splitlines() if l.startswith('{"rec"')][-1]))
    top = lambda d: {k.split(".")[0] for k in d}
    assert top(rec["dense"]) <= top(rec["sparse"])
    assert not [k for k, v in rec["dense"].items() if v == v and not math.isfinite(rec["sparse"].get(k, 0.))]
    assert all(rec[b]["stop." + k] <= rec[b]["stop_lines." + k] for b in rec for k in ("curve", "solve", "theta", "map"))
    for k in ("smin", "rows.0", "rows.1", "seam.0", "seam.1", "its", "npts"): assert math.isclose(rec["sparse"][k], rec["dense"][k], rel_tol=1e-6, abs_tol=1e-12), k
    assert rec["sparse"]["resid"] < 1e-12

def test_default_build_and_its_needs(tmp_path):
    code = ("import sys\nfor m in ('numba', 'cvxopt'): sys.modules[m] = None\nimport version; assert version.DEFAULT == 'dense'; version.load('sparse'); assert version.used == 'sparse' and 'saddle_lu' in sys.modules\n"
            "import saddle_lu, numpy as np\nr = np.random.default_rng(0); A = r.standard_normal((40, 40)); G = A @ A.T + 40*np.eye(40); C = r.standard_normal((5, 40)); saddle_lu.Saddle(G, np.eye(40), C)\nC[3] = C[2]*(1 + 1e-9)\n"
            "try: saddle_lu.Saddle(G, np.eye(40), C)\nexcept (saddle_lu.Singular, np.linalg.LinAlgError): print('stopped')\n"
            "try: version.load('dense')\nexcept RuntimeError: print('one build')\n")
    env = {k: v for k, v in os.environ.items() if k not in ("CREST_STEP", "DIAG")}
    p = subprocess.run(["bash", "-c", f'source "{ROOT}/env.sh" seriesT 24 1 && exec "{sys.executable}" -c "$CODE"'], cwd=tmp_path, env={**env, "CODE": code}, capture_output=True, text=True); assert p.returncode == 0, p.stderr[-2000:]
    assert p.stdout.split("\n")[:2] == ["stopped", "one build"]
    call = lambda code, **e: run(f'exec "{sys.executable}" -c "$CODE"', tmp_path, CODE=code, **e)
    p = call("import version; version.load('sparse')", DIAG="light"); assert p.returncode != 0 and "every diagnostic" in p.stderr
    p = call("import version, sys; version.load(); assert version.used == 'dense' and 'a4' not in sys.modules"); assert p.returncode == 0, p.stderr[-2000:]
