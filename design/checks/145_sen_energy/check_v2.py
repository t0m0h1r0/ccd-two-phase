"""V-145-sen: version 2 of the fixed table against the reader (made records only).  usage: check_v2.py DIR_OF_THE_READER DIR_WITH_A_GATE_RECORD (made by the real envgate.py with an empty script)"""
import sys, math, random, importlib.util, json, shutil, tempfile, os
sp = importlib.util.spec_from_file_location("reader", sys.argv[1] + "/145_energy_read.py"); T = importlib.util.module_from_spec(sp); sp.loader.exec_module(T); n = [0, 0]
def say(t, ok, v=""): n[0] += bool(ok); n[1] += 1; print("ok " if ok else "NO ", t, v)
def table_row(r, kind):
    """the rows 2-8 of section 4, written again from the text of the table"""
    p = r[1:]; K = V = W = D = J = 0.; d, tol = [], []
    for q in p: e = q["E_step"]; x = e["before"] + q["work"] - e["visc"] - q["dsurf"]; d.append(x - e["after"]); tol.append(2*q["q_mid"]*(2*q["st_E"])**.5 + q["q_end"]*(2*max(x, 0.))**.5 + 1e-13*(e["before"] + e["after"] + e["visc"] + abs(q["work"]) + abs(q["dsurf"]))); V += e["visc"]; K += tol[-1]; W += abs(q["work"]); D += d[-1]
    if kind == 2 and any(q["work"] for q in p): return 1
    if any(a < -b for a, b in zip(d, tol)): return 2
    if sum(max(b["E_step"]["before"] - a["E_step"]["after"], 0.) for a, b in zip(p, p[1:])) > V/1000 + K: return 3
    if kind == 2 and any(b["E_step"]["before"] + a["dsurf"] > a["E_step"]["before"] + a["work"] + t for a, b, t in zip(p, p[1:], tol)): return 4
    if kind == 1 and D > V/100 + K: return 5
    if V <= 1e4*K: return 6
    if kind == 1 and W <= 1e4*K: return 7
    return 8
g = random.Random(5); seen, bad, words, ctl = {}, 0, 0, {}
for i in range(4000):
    kind = g.choice((1, 2)); M = g.choice((6, 24, 54, 400)); r = T.made(M=M, q=10**g.uniform(-11, -5), loss=g.choice((0., .005, .02)), seam=g.choice((0., 5e-4, 2e-3, 3e-3, -.02)), work=g.choice((0., 1e-4, 1e-2, .6, 3.)) if kind == 1 or g.random() < .1 else 0., front=g.random() < .5)
    if g.random() < .15: k = g.randrange(1, M + 1); r[k]["E_step"]["after"] += 10**g.uniform(-9, -4)
    a, w = T.judge(r, M, True, kind); bad += a != table_row(r, kind); seen[kind, a] = seen.get((kind, a), 0) + 1; words += kind == 1 and "この走りでは増えない" in w
    for c in T.controls(r, M, True, kind): ctl[c] = ctl.get(c, 0) + 1
say("4000 made records: row of the reader = row of the table (written again)", bad == 0, dict(sorted(seen.items()))); say("no record of set 1 gets the word of set 2", words == 0); say("changed copies always give their rows", not ctl, ctl)
r = T.made(q=.0279/1.5e4/(24*3*math.sqrt(.47)), work=.6); say("hole of row 7: load of .6 of the dissipation, allowance 1/15000", T.judge(r, 24, True, 1)[0] == 7, T.judge(r, 24, True, 1)[1])
B = T.BODY[1]; say("set word with one row 7", T.group({**{x: (8, "") for x in B}, "r1_24": (7, "")}, 1) == "一部は読めない：r1_24")
t = tempfile.mkdtemp()
try:
    os.makedirs(t + "/f1000_24"); open(t + "/f1000_24/log", "w").write("{}\n"); shutil.copy(sys.argv[2] + "/f1000_24.145_energy_run.env.json", t); say("record written by the real gate is taken", T.gate([t], "f1000_24", (1000, 24, 24, 0.)) == []); say("   but not for the density ratio 100", T.gate([t], "f1000_24", (100, 24, 24, 0.)) != [], T.gate([t], "f1000_24", (100, 24, 24, 0.))); say("   and not for N = 36", T.gate([t], "f1000_24", (1000, 36, 54, 0.)) != [])
finally: shutil.rmtree(t)
print(f"{n[0]}/{n[1]}")
