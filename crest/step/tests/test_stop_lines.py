"""setups/stop_tau_h4: the scripts of the runs with the stop lines tau h^4 are the ones of the record (MANIFEST.json), and the first step (theorem A setting, N = 24, density ratio 100) reproduces the kept one with every stop line reached. About 1 minute. Needs requirements/cpu.lock only."""
import hashlib, json, os, re, subprocess, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); HERE = os.path.join(ROOT, "setups", "stop_tau_h4")

def test_manifest():
    man = json.load(open(os.path.join(HERE, "MANIFEST.json"))); assert sorted(man) == sorted(f for f in os.listdir(HERE) if f.endswith(".py") and f != "check24.py")      # check24.py was written after the runs: no run used it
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

def test_check24(tmp_path):
    """check24.py on a log made from its own table: exit 0; one value moved past its line: 1; another setting: 2"""
    f = os.path.join(HERE, "check24.py"); src = open(f).read(); env = {}; exec(src[src.index("REF = "):src.index("L = [")], env); lines = dict(curve=1., solve=1., theta=1., map=1.)
    head = dict(N=24, Nc=16, M=24, r=100., mmu=1., R=.26, center=[.5473, .5119], SGM=.1, theta=.08, CASE="tgs", shift=0.); near = lambda k: min(env["REF"], key=lambda q: abs(q - k))
    def code(name, move=0., **other):
        d = tmp_path/name; d.mkdir(); L = [dict(head={**head, **other}), dict(lines=lines)]
        for k in range(25): a, b, g, e = env["REF"][near(k)]; L.append(dict(rec=dict(k=k, e_L=a, un_L=1., e_H=b, un_H=1., e_G=g*(1 + move*(k == 16)), E=e, area=env["AREA"], bad_w=0., stop={q: .5 for q in lines})))
        (d/"log").write_text("\n".join(json.dumps(q) for q in L + [dict(done=True)]) + "\n"); return subprocess.run([sys.executable, "-I", f, str(d)], capture_output=True, text=True).returncode
    assert [code("same"), code("inside", 5e-9), code("moved", 2e-8), code("other", r=1000.)] == [0, 0, 1, 2]

def test_no_name_is_shared():
    """crest/step puts itself first on the path when it is loaded, so a module of the same name there would silently replace the one the run scripts mean (found in #757: stop.py)"""
    mods = lambda d: {f for f in os.listdir(d) if f.endswith(".py")}
    assert not mods(ROOT) & mods(HERE) and not mods(ROOT) & mods(os.path.join(ROOT, "setups"))
