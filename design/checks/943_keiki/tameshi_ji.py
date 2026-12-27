"""機械の照らし（terashi.py）の試し：この置き場の写しが通り、偽の写しが外れる事。  tameshi_ji.py 名"""
import json, os, sys
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import terashi as t
r = t.all_pairs(); o = dict(real={n: [k, not bad] for n, k, bad in r}); src = t.read(os.path.join(t.STOP, "ts_gate.py")); cp = t.read(os.path.join(t.HERE, "ts_gate_a.py")); th = t.read(os.path.join(t.STEP, "theta.py")); one = t.function(th, "one"); u = t.function(t.read(os.path.join(t.HERE, "utsushi.py")), "one")
def sub(s, a, b): assert s.count(a) == 1, a; return s.replace(a, b)
last = "    KI.quiet = False  #943+\n"; L = cp.splitlines(True)
fake = {"value changed (1e-15 -> 1e-14)": (one, sub(u, "if ch < 1e-15: break", "if ch < 1e-14: break")), "one blank more": (one, sub(u, "    X = x.copy()", "    X  = x.copy()")), "line removed": (one, sub(u, "    X = x.copy()\n", "")), "changed line that carries the mark": (one, sub(u, "    X = x.copy()\n", "    X = x*1  #943+\n")), "added without the mark": (one, sub(u, last, last + "    pass\n")),
        "added line assigns to X": (one, sub(u, last, last + "    X = X + 0  #943+\n")), "added line writes into X": (one, sub(u, last, last + "    X[0] = 0  #943+\n")), "added return": (one, sub(u, last, last + "    return x  #943+\n")), "added string that swallows lines": (one, sub(u, last, last + "    q_ = '''  #943+\n")), "added else": (one, sub(u, last, last + "    else: pass  #943+\n")), "no added line": (one, one),
        "gate: one factor changed": (src, sub(cp, "- TAU/2*(Sm.A @ ym) +", "- TAU*(Sm.A @ ym) +")), "gate: two lines swapped": (src, "".join(L[:7] + [L[8], L[7]] + L[9:])), "gate: added line over an existing key": (src, sub(cp, 'o["q_a"]', 'o["q"]'))}
o["fake"] = {n: not t.check(a, b)[1] for n, (a, b) in fake.items()}; three = "a = 1\nb = 2\nc = 3\n"
o["kaeta"] = dict(right=not t.changed(three, "a = 1\nb = 5\nc = 3\n", [2]), one_more=not t.changed(three, "a = 1\nb = 5\nc = 4\n", [2]), not_changed=not t.changed(three, three, [2]), longer=not t.changed(three, three + "d = 4\n", [2]))
o["ok"] = all(v[1] for v in o["real"].values()) and not any(o["fake"].values()) and o["kaeta"] == dict(right=True, one_more=False, not_changed=False, longer=False); print(json.dumps(o, indent=1)); sys.exit(int(not o["ok"]))
