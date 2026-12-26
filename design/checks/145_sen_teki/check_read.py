"""V-145-sen: the reader read145.py against the two tables of 145_teki_LINES.md, written again from their text; made records only.  usage: check_read.py TMP  (environment of go145.sh)"""
import sys, os, math, json, random, io, contextlib, shutil, numpy as np
import read145 as RD, tools145 as TL
n = [0, 0]
def say(t, ok, v=""): n[0] += bool(ok); n[1] += 1; print("ok " if ok else "NO ", t, v)
S = -3.51323226 + 9.73412177j; t = np.arange(31)/80; f = lambda s, ph=0.: np.exp(1j*(ph - math.pi/4) + s*t).real; rms = lambda x: math.sqrt(sum(float(q)**2 for q in x)/len(x))
def refit(y):
    """own fit: for s on the plane the best C is linear; Nelder-Mead on s"""
    T = t[1:]
    def cost(p): e = np.exp((p[0] + 1j*p[1])*T); A = np.stack([e.real, -e.imag], 1); c = np.linalg.lstsq(A, y, rcond=None)[0]; return float(((A @ c - y)**2).sum())
    X = [np.array([-3.5, 9.7]), np.array([-3.2, 9.7]), np.array([-3.5, 10.])]; F = [cost(x) for x in X]
    for _ in range(260):
        i = np.argsort(F); X = [X[j] for j in i]; F = [F[j] for j in i]; m = (X[0] + X[1])/2; r = 2*m - X[2]; fr = cost(r)
        if fr < F[0]: e = 3*m - 2*X[2]; fe = cost(e); X[2], F[2] = (e, fe) if fe < fr else (r, fr)
        elif fr < F[1]: X[2], F[2] = r, fr
        else:
            c = (m + X[2])/2; fc = cost(c)
            if fc < F[2]: X[2], F[2] = c, fc
            else: X = [X[0], (X[0] + X[1])/2, (X[0] + X[2])/2]; F = [cost(x) for x in X]
    return complex(*X[0])
def row_W(a):
    for q in a.values():
        if abs(q[0] - .70711) > 1e-3: return 2
    for q in a.values():
        z = next(((j + q[j]/(q[j] - q[j + 1]))/80 for j in range(30) if q[j] > 0 >= q[j + 1] or q[j] < 0 <= q[j + 1]), None)
        if z is None or not .2 <= z <= .3: return 3
    x = f(S)[1:]; E = {N: rms(a[f"W_{N}"][1:] - x)/rms(x) for N in (24, 36, 48)}; V = rms(a["Wp_24"][1:] - a["W_24"][1:])/rms(x)/24; s = refit(a["W_48"][1:]); size = abs(s.imag/S.imag - 1) <= .0016 and abs(s.real/S.real - 1) <= .007; slope = math.log(E[24]/E[48])/math.log(2) >= 1.8
    if V > E[48]/3 or E[48] < 1.5e-5: return 4 if size else 5
    return {(1, 1): 6, (1, 0): 7, (0, 1): 8, (0, 0): 9}[int(slope), int(size)]
g = random.Random(7); seen, bad = {}, []
for i in range(300):
    p, c = g.choice((1, 2, 3, 4)), 10**g.uniform(-4.5, -1)*complex(g.gauss(0, 1), g.gauss(0, 1)); lim = g.choice((S, S, -3.46486 + 9.70222j)); s = {N: lim + S*c*(24/N)**p for N in (24, 36, 48)}; ph = g.choice((0,)*8 + (.01,)); v2 = g.choice((0, 0, 1e-5, 3e-3))
    a = {f"W_{N}": f(s[N], ph) for N in s}; a["Wp_24"] = f(s[24], ph) + 24*v2*np.sin(9*t); want = row_W(a); got = RD.judge_W({}, {k: dict(a=list(q), b=[0.]*31) for k, q in a.items()}); seen[got[0]] = seen.get(got[0], 0) + 1; bad += [(want, got[0])] if want != got[0] else []
say("wave: 300 made sets, row of the reader = row written again (own fit)", not bad, f"{dict(sorted(seen.items()))} {bad[:5]}")
def row_S(v):
    if any(q["area"] > 1e-12 for q in v.values()): return 2
    over = {k: [i for i, (u, m) in enumerate(zip(q["U"], q["Um"])) if u > 1e-11 or m > 1e-9] for k, q in v.items()}; ok = {k: all(v[k]["U"][i] <= v[k]["Qn"][i] for i in o) for k, o in over.items()}
    if over["S0_24"]: return 3 if ok["S0_24"] else 4
    if max(v["S2_24"]["U"]) > 1.02*3.694e-6 or max(v["S2_36"]["U"]) > 1.02*2.767e-7: return 5
    if any(over[k] and not ok[k] for k in ("S1_24", "S1_36")): return 6
    if any(over[k] for k in ("S1_24", "S1_36")): return 7
    if any(max(map(abs, v[k]["p"])) > 1e-6 or max(v[k]["shape"]) > 1e-5 for k in v if k != "S0_24"): return 8
    return 9 if max(v["S2_24"]["U"]) < 1e-9 else 10
RD.curve = lambda *a, **k: None; geo = {}; RD.pressure = lambda *a: geo["p"].pop(0); RD.shape = lambda c: geo["h"].pop(0); seen, bad = {}, []
for i in range(4000):
    v, r = {}, {}
    for k in ("S0_24", "S1_24", "S2_24", "S1_36", "S2_36"):
        M = RD.RUNS[k][2]; top = 10**g.uniform(-13, -11.1 if g.random() < .85 else -7) if k[1] in "01" else 10**(g.uniform(-9.3, -5.6) if k == "S2_24" else g.uniform(-9, -6.5)); U = [0.] + [top*g.random() for _ in range(M)]; Um = [x*g.choice((1, 30, 90)) for x in U]; q = 10**g.uniform(-14, -10.5); rec = [dict(k=j, u_rho=U[j], umax_L=Um[j], umax_H=U[j], area=.2*(1 + (g.random() < 2e-5)*1e-11), **(dict(q_mid=q, q_end=q) if j else {})) for j in range(M + 1)]
        geo["p"], geo["h"] = [g.choice((1e-9,)*12 + (-2e-6,)) for _ in range(2)], [g.choice((2e-6,)*12 + (2e-5,)) for _ in range(2)]; w = dict(U=U, Um=Um, Qn=[3*q*j for j in range(M + 1)], area=max(abs(x["area"]/rec[0]["area"] - 1) for x in rec), p=list(geo["p"]), shape=list(geo["h"])); v[k] = w; r[k] = RD.still("", k, rec)
    a, b = row_S(v), RD.judge_S({k: [] for k in v}, r)[0]; seen[b] = seen.get(b, 0) + 1; bad += [(a, b)] if a != b else []
say("still: 4000 made sets, row of the reader = row written again", not bad, f"{dict(sorted(seen.items()))} {bad[:5]}")
for m, s_ in (("right answer", S), ("density ratio 100", -3.46486 + 9.70222j)): q = RD.fit(f(s_)[1:], t[1:]); say(f"fit, {m}: off by {100*(q.real/S.real - 1):+.3f} %, {100*(q.imag/S.imag - 1):+.3f} %", abs(q - s_) < 1e-9)
# mouths, on made folders
del RD.curve; import importlib; importlib.reload(RD); A = sys.argv[1] + "/mine"
def go(*a):
    b = io.StringIO()
    with contextlib.redirect_stdout(b): c = RD.main([A, *a])
    return c, b.getvalue().strip()
def fresh(**k): TL.make(A, **k)
fresh(); os.remove(A + "/S1_24/gate.jsonl"); c, o = go("--control", RD.FIX); print("   the gate of S1_24 is still to come, --control:", c, o, "| used up:", os.path.exists(A + "/control145.json")); fresh(); os.remove(A + "/W_48/gate.jsonl"); c, o = go("--open", RD.FIX); print("   the gate of W_48 is still to come, --open:", c, [l for l in o.split("\n") if "行 1" in l], "| used up:", os.path.exists(A + "/read145.json"))
fresh(); L = open(A + "/S2_36/log").read().splitlines()[:60]; open(A + "/S2_36/log", "w").write("\n".join(L) + "\n"); c, o = go("--open", RD.FIX); print("   S2_36 broke off by an exception that writes no 'died':", c, o)
c = 0; txt = ""
for u in (dict(S0_24=7.77e-9, S2_24=8.88e-10), dict(S1_24=6.66e-8), dict(S2_24=9.99e-6), {}): fresh(u=u); k, o = go("--control", RD.FIX); txt += o + open(A + "/control145.json").read(); print("   control:", {**u}, "->", k, o)
say("control: no number of the made flows in the text or the file", not any(x in txt for x in ("7.7", "8.8", "6.6", "9.9", "e-0")))
shutil.rmtree(A); print(f"{n[0]}/{n[1]}")
