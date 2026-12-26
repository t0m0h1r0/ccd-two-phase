"""V-145-sen: own examples for the reader 145_energy_read.py (made records only, no run is read).  usage: check_read.py DIR_OF_THE_READER"""
import sys, os, json, copy, io, math, shutil, tempfile, contextlib, importlib.util
from fractions import Fraction as Q
from decimal import Decimal, getcontext
import numpy as np
getcontext().prec = 40; sp = importlib.util.spec_from_file_location("reader", sys.argv[1] + "/145_energy_read.py"); T = importlib.util.module_from_spec(sp); sp.loader.exec_module(T); n = [0, 0]
def say(t, ok, v=""): n[0] += bool(ok); n[1] += 1; print("ok " if ok else "NO ", t, v)
# 1. arithmetic by hand (decimal numbers, 40 digits): d, seam, allowance of three different steps
rows = [("0.31", "0.2874", "0.021", "-0.0042", "-0.0031", "2e-7", "5e-7", "0.298"), ("0.2875", "0.2911", "0.0205", "0.027", "0.0021", "3e-9", "7e-9", "0.289"), ("0.29", "0.262", "0.02", "0.0", "-0.0004", "1e-11", "0", "0.27")]
rec = [dict(k=0)] + [dict(k=i + 1, E_step=dict(before=float(b), after=float(a), visc=float(v)), work=float(w), dsurf=float(s), q_mid=float(q), q_end=float(p), st_E=float(e), bad_w=0.) for i, (b, a, v, w, s, q, p, e) in enumerate(rows)]
o, j = T.table(rec[1:])
for i, r in enumerate(rows):
    b, a, v, w, s, q, p, e = map(Decimal, r); x = b + w - v - s; tol = 2*q*(2*e).sqrt() + p*(2*max(x, 0)).sqrt() + Decimal("1e-13")*(b + a + v + abs(w) + abs(s)); say(f"step {i + 1}: d = {x - a}, tol = {tol:.12e}", abs(Decimal(o[i + 1]["d"]) - (x - a)) < Decimal("1e-16") and abs(Decimal(o[i + 1]["tol"])/tol - 1) < Decimal("1e-13"))
say("seams .0001, -.0011", abs(j[1] - 1e-4) < 1e-16 and abs(j[2] + 1.1e-3) < 1e-16 and set(j) == {1, 2})
# 2. a small scheme: damped waves with a surface spring, midpoint stage, projection on a turning subspace; the energies are computed from the state
def run(M=40, fault="", seed=3, load=.3, tilt=2e-4, m=12):
    g = np.random.default_rng(seed); W = 1 + g.random(m); W /= W.sum(); y = g.standard_normal(m); y *= np.sqrt(.5/(y @ (W*y))); A = np.diag(W)*4 + .2*np.ones((m, m))/m; c = np.array([.1]); Kc = W[None, :]*.5; tau = .075/M; E = lambda u, w=W: float(u @ (w*u))/2; ga = .1; r = [dict(k=0)]
    for k in range(1, M + 1):
        f = load*W*np.cos(np.arange(m) + k*tau*5); G = np.diag(W) + tau/2*A + ga*tau**2/2*Kc.T @ Kc; ym = np.linalg.solve(G, W*y + tau/2*(f if fault != "sign in the step" else -f) - ga*tau/2*(Kc.T @ (2*c)))
        c1 = c + tau*Kc @ ym; z = 2*ym - y; n_ = np.ones(m) + g.standard_normal(m); n_ /= np.sqrt(n_ @ (W*n_)); tl = tilt if fault != "loses" else 5e-2; y1 = z - tl*(n_ @ (W*z))*n_
        r.append(dict(k=k, bad_w=0., E_step=dict(before=E(y), after=E(y1), visc=float(tau*ym @ A @ ym)), work=float(tau*f @ ym), dsurf=float(ga*(c1 @ c1 - c @ c)), q_mid=1e-13, q_end=1e-13, st_E=E(ym))); c = c1; y = y1*(1 + {"seam": 1e-5, "small seam": 2e-6}.get(fault, 0.))
    return r
for t, f, kind, load, want in (("right, set 1", "", 1, .3, 8), ("right, no load, set 2", "", 2, 0., 8), ("seam adds 4e-6 of the energy per step (under the line)", "small seam", 1, .3, 8), ("seam adds 2e-5 of the energy per step", "seam", 1, .3, 3), ("same, set 2", "seam", 2, 0., 3), ("projection loses too much", "loses", 1, .3, 5), ("load enters with the other sign than the record says", "sign in the step", 1, .3, 2)):
    r = run(fault=f, load=load); o, j = T.table(r[1:]); V = sum(q["E_step"]["visc"] for q in r[1:]); J = sum(max(b["E_step"]["before"] - a["E_step"]["after"], 0) for a, b in zip(r[1:], r[2:])); D = sum(q["E_step"]["before"] + q["work"] - q["E_step"]["visc"] - q["dsurf"] - q["E_step"]["after"] for q in r[1:]); g = T.judge(r, 40, True, kind); say(f"{t}: seams/V {J/V:.2e}, d/V {D/V:.2e} -> row {g[0]}", g[0] == want, g[1]); c = T.controls(r, 40, True, kind); say("   changed copies give their rows", c == [], c)
# 3. row 7 of the table
q = lambda ratio: .0279/ratio/(24*3*math.sqrt(.47))
for ratio, work in ((1.5e4, .6), (5.8e6, 1e-3), (5.8e6, 5e-3)): r = T.made(q=q(ratio), work=work); print("    row 7: V/K about %.1e, load gives %g of the dissipation ->" % (ratio, work), T.judge(r, 24, True, 1))
r = T.made(q=q(5.8e6), work=1e-3); print("    set 2 with work 1e-3 of the dissipation ->", T.judge(r, 24, True, 2))
# 4. a large negative seam before the changed step (a right record may have it): the changed copy no longer reaches row 3
r = T.made(); V = .0279; [r[k]["E_step"].update(before=r[k]["E_step"]["before"] - .006*V, after=r[k]["E_step"]["after"] - .006*V) for k in range(8, 25)]; print("    one seam of -.6 % of the dissipation after step 7:", T.judge(r, 24, True, 1)[0], "changed copies that fail:", T.controls(r, 24, True, 1))
# 5. mouth without values: every measured number is a marked one; none may appear in the text.  Then the refusals.
t = tempfile.mkdtemp()
def cap(f):
    b = io.StringIO()
    with contextlib.redirect_stdout(b), contextlib.redirect_stderr(b): c = f()
    return c, b.getvalue()
try:
    for kind in (1, 2):
        for x, (de, N, M, s) in {**T.BODY[kind], **T.MORE[kind]}.items(): r = T.made(M, E0=.7373731, D=.0838383, work=.1 if kind == 1 else 0., q=.01*.075/M/N**4); T.write(t, x, kind, r, u0_L=.6464641)
    vals = set()
    for x in ("n24", "f100_24"):
        for l in open(f"{t}/{x}/log"):
            def walk(v): [walk(z) for z in (v.values() if isinstance(v, dict) else v)] if isinstance(v, (dict, list)) else vals.add(repr(v)[:6]) if isinstance(v, float) and v not in (0., 1.) else None
            q_ = json.loads(l); walk(q_.get("rec", {})); walk(dict(u=q_.get("head", {}).get("u0_L", 0.)))
    c, s = cap(lambda: T.closed([t])); say("mouth without values: complete, no measured number in the text", c == {1: 26, 2: 4} and not any(v in s for v in vals if len(v) >= 5) and "e-" not in s, f"{len(vals)} numbers looked for"); L = [json.loads(l) for l in open(f"{t}/n24/log")]
    L[9]["rec"]["E_step"]["after"] = math.nan; L[10]["rec"]["work"] = 9.87654321; L[11]["rec"].pop("st_E"); L[12]["rec"]["bad_w"] = 3.21e-5; open(f"{t}/n24/log", "w").write("\n".join(map(json.dumps, L))); c, s = cap(lambda: T.closed([t])); say("same with a spoiled record", c[1] == 25 and not any(v in s for v in ("9.87", "3.21", ".7373")), [l for l in s.split("\n") if " n24:" in l][0]); T.write(t, "n24", 1)
    op = lambda sha=T.TABLE_SHA, kind=1, **k: cap(lambda: T.open_(sha, kind, [t], tools_ok=True, **k)); shut = lambda name, a: say("not opened: " + name, a[0] == 3 and "|" not in a[1] and "0.7" not in a[1], a[1].strip()[:90])
    say("opens when all is right", op()[0] == 0); shut("SHA of another file", op("a"*64)); shut("first 63 letters of the SHA", op(T.TABLE_SHA[:63])); f = t + "/t.md"; open(f, "w").write(open(T.TABLE).read().replace("V/1000", "V/100 ")); shut("table with another line", op(table_file=f)); shut("set 1 records as set 2", (lambda: (shutil.rmtree(t + "/f100_24"), shutil.copytree(t + "/n24", t + "/f100_24"), op(kind=2))[2])()); T.write(t, "f100_24", 2)
    for nm, h in (("gamma", dict(SGM=.2)), ("steps", dict(M=23)), ("end time", dict(T=.0751)), ("WT", dict(WT="half")), ("tau", dict(tau=.003)), ("force = exact in set 2", dict(force="exact"))): T.write(t, "f100_24", 2, **h); shut(nm, op(kind=2))
    T.write(t, "f100_24", 2); r = T.made(23, work=0.); T.write(t, "f100_24", 2, r); c, s = op(kind=2); say("one row short but 'done': opens, row 1", c == 0 and "f100_24 | 1 |" in s); T.write(t, "f100_24", 2, done=None); shut("not finished", op(kind=2))
    b = [json.loads(l) for l in open(f"{t}/n36/log")]; print("    names in the head that the reader does not compare:", sorted(set(b[0]["head"]) - {"N", "Nc", "M", "r", "mmu", "theta", "NTH", "CASE", "WT", "WL", "SGM", "R", "shift", "T", "tau", "center", "force", "driver", "sha256"}))
finally: shutil.rmtree(t)
print(f"{n[0]}/{n[1]}")
