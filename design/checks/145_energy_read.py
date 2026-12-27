"""Reader of the fixed table 145_energy_LINES.md ("the energy does not grow by itself").
145_energy_read.py DIR [DIR ...]                                  NO VALUE is printed: settings against the table, number of rows, missing keys, NaN, end of the run. DIR/<run>/log
145_energy_read.py --tools                                        tool rows (known answers, made records only)
145_energy_read.py --open SHA256 --set 1|2 [--died RUN,..] DIR .. words and table of one set. SHA256 = that of 145_energy_LINES.md; refused (exit 3, no value read out) if it is another one, if a tool row fails, or if one
                                                                  run of the set is missing, unfinished or has another setting. --died names a run that broke off (row 1 of the table)."""
import contextlib, copy, hashlib, io, json, math, os, shutil, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); STEP = os.path.join(HERE, "..", "..", "crest", "step"); TABLE = os.path.join(HERE, "145_energy_LINES.md"); DRIVER = os.path.join(HERE, "145_energy_run.py")
TABLE_SHA = "bd657dca920261ae8feb61cc404c92f470ef5c66f831c8b162a155b8024835cf"      # version 2
BODY = {1: {**{f"n{N}": (100, N, M, 0.) for N, M in ((24, 24), (36, 54), (48, 96))}, "n60_run": (100, 60, 150, 0.), **{f"r{r}_{N}": (r, N, M, 0.) for r in (1, 1000) for N, M in ((24, 24), (36, 54), (48, 96))},
            **{f"s{N}{c}": (100, N, M, s) for N, M in ((36, 54), (48, 96), (60, 150)) for c, s in (("p", .3), ("m", -.3))}},
        2: {f"f{r}_{N}": (r, N, M, 0.) for r in (100, 1000) for N, M in ((24, 24), (36, 54))}}      # run: density ratio, N, steps, shift (cells)
MORE = {1: {**{f"t{M}": (100, 48, M, 0.) for M in (12, 24, 48)}, **{f"h24_{M}": (100, 24, M, 0.) for M in (6, 12, 48)}, "h36_9": (100, 36, 9, 0.), **{f"k48_{M}": (1000, 48, M, 0.) for M in (12, 24, 48)}}, 2: {}}
KEYS = ("work", "dsurf", "q_mid", "q_end", "st_E", "bad_w"); ES = ("before", "after", "visc"); SIDE = ("E", "mass_L", "mass_H", "e_L")
UNREAD, GOOD = "読めない", {1: "仕事と散逸で説明できない増えは無い", 2: "この走りでは増えない"}
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest(); number = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)
def manifests(): return json.load(open(os.path.join(STEP, "MANIFEST.json"))), json.load(open(os.path.join(STEP, "setups", "stop_tau_h4", "MANIFEST.json")))
def setting(name, spec, kind, L, man):
    """differences of the head from the table (names of the settings only)"""
    h = next((q["head"] for q in L if "head" in q), None)
    if not isinstance(h, dict): return ["no head"]
    r, N, M, s = spec; old = name == "n60_run"; want = dict(N=N, Nc=2*N//3, M=M, r=r, mmu=1, theta=.08, NTH=64*(2*N//3), CASE="tgs", WT="mass", WL=(1/r)/(1 + 1/r), SGM=.1, R=.26, shift=s, T=.075, tau=.075/M)
    ok = lambda a, b: a == b if isinstance(b, str) else number(a) and abs(a - b) <= 1e-12*max(1, abs(b)); bad = [k for k, v in want.items() if not ok(h.get(k), v)]; c = h.get("center")
    if not (isinstance(c, list) and len(c) == 2 and all(ok(a, b + s/N) for a, b in zip(c, (.5473, .5119)))): bad.append("center")
    if h.get("force") != (None if kind == 1 else "none"): bad.append("force")
    if kind == 2 and h.get("driver") != sha(DRIVER): bad.append("driver")
    base, stop = man; S = h.get("sha256") or {}; bad += [f"sha256 {f}" for f in ("fastA.py", "fastpy.py", "r3t.py", "r3o2.py", "r3r_d.py", "r2space.py", "theta.py") if S.get(f) not in (base[f]["sha256_used"], base[f]["sha256_copy"])]
    line = [q for q in L if "lines" in q]
    if old: return bad + (["stop lines of the later version"] if line or "stop.py" in S else [])
    script = "ts.py" if kind == 2 else next((f for f in ("tac.py", "ts.py", "tt.py", "tg.py") if name in stop[f]["runs"]), None)
    if script is None or S.get("ta.py") not in (stop[script]["sha256_used"], stop[script]["sha256_copy"]): bad.append("sha256 run script")
    if S.get("stop.py") != stop["stop.py"]["sha256_used"]: bad.append("sha256 stop.py")
    if len(line) != 1 or line[0].get("CQ") != .01: bad.append("stop lines")
    return bad
def load(dirs, name):
    p = next((os.path.join(d, name, "log") for d in dirs if os.path.isfile(os.path.join(d, name, "log"))), None)
    if p is None: return None
    L = []
    for l in open(p):
        try: q = json.loads(l)
        except ValueError: q = None
        L.append(q if isinstance(q, dict) and isinstance(q.get("rec", {}), dict) else dict(broken=True))      # half-written line, null, a line or a row that is not a set of columns
    return L
LINE = lambda N, M: (lambda u: dict(curve=min(2.6e-14, u), solve=u, theta=u/(2*math.sqrt(2*math.pi*.26)), map=min(8.9e-16, u)))(.01*.075/M/N**4)      # stop lines of setups/stop_tau_h4/stop.py
def bad_columns(v):
    """True if a number that is not finite, or something that is not a number, is anywhere in a column"""
    return any(map(bad_columns, v.values() if isinstance(v, dict) else v)) if isinstance(v, (dict, list)) else not number(v)
def damage(name, spec, kind, L, man, dirs):
    """broken places of a record beside the columns of the lines (row 1 of the table; #842 8104762642, 2); names only, the same for the two mouths"""
    N, M = spec[1:3]; o = []; r = recs(L); h = [q["head"] for q in L if "head" in q]; old = name == "n60_run"; n = sum("broken" in q for q in L); at = [q for q in r if q.get("k") == 0]
    if n: o.append(f"読めない行 {n}")
    if len(h) > 1: o.append(f"頭が {len(h)} つ")
    if kind == 1 and any(isinstance(q, dict) and "driver" in q for q in h): o.append("組①の頭に driver")
    if old and h and (h[0].get("sha256") or {}).get("ta.py") not in (man[0]["setups/ta.py"]["sha256_used"], man[0]["setups/ta.py"]["sha256_copy"]): o.append("sha256 ta.py")
    if len(at) != 1 or r[0] is not at[0]: o.append("歩 0 の行")
    o += [f"記録だけの欄 {k}" for k in SIDE if len(r) != M + 1 or not all(number(q.get(k)) for q in r)]; x = sorted({str(k) for q in L if "broken" not in q for k, v in (q["rec"] if "rec" in q else q).items() if k not in ("head", "done", "stopped") and bad_columns(v)}); o += [f"数でない物：{'・'.join(x)}"] if x else []
    if not old:
        w = LINE(N, M); g = [q["lines"] for q in L if "lines" in q]; f = lambda v, k: v.get(k) if isinstance(v, dict) else None
        if not all(isinstance(q, dict) and set(q) == set(w) and all(number(q[k]) and abs(q[k]/w[k] - 1) <= 1e-9 for k in w) for q in g): o.append("停止の線の値（lines）")
        a, b = (sorted({k for q in steps(r) for k in w if t(f(q.get("stop"), k), w[k])}) for t in (lambda v, w_: not number(v) or v < 0, lambda v, w_: number(v) and v > w_*(1 + 1e-12))); o += [f"停止の欄の欠け：{'・'.join(a)}"] if a else []; o += [f"停止の線を超える：{'・'.join(b)}"] if b else []
    if kind == 2: q = json.load(open(gate_file(dirs, name))); v = sorted((set(q) - {"script", "values", "case"}) | (set(q["values"]) - KNOWN()) | (set(q.get("case") or {}) - {"RHO", "N", "M", "SHIFT"})) if not gate(dirs, name, spec) else []; o += [f"環境の門に余分な鍵：{'・'.join(v)}"] if v else []
    return o
recs = lambda L: [q["rec"] for q in L if "rec" in q]; steps = lambda r: [q for q in r if q.get("k") != 0]
gate_file = lambda dirs, name: next((os.path.join(d, name + ".145_energy_run.env.json") for d in dirs if os.path.isfile(os.path.join(d, name, "log"))), "")
def KNOWN(): sys.path.insert(0, STEP); import envgate; sys.path.pop(0); return envgate.KNOWN
def gate(dirs, name, spec):
    """record of the environment gate beside the folder of a run of set 2 (envgate.py, looked at again with its own rule); names only"""
    p = gate_file(dirs, name)
    if not os.path.isfile(p): return ["環境の門の記録が無い"]
    sys.path.insert(0, STEP); import envgate; sys.path.pop(0)
    try: q = json.load(open(p)); v = {k: x for k, x in q["values"].items() if x != "unset"}; _, bad = envgate.look(v, {"RHO": str(spec[0])}); q.get("case") and dict(q["case"]); bad = [b.split(":")[0] for b in bad] + [k for k in ("NGQ", "NGCT", "N", "M") if k not in v]
    except (ValueError, KeyError, AttributeError, TypeError): return ["環境の門の記録が読めない"]
    if v.get("N") != str(spec[1]) or v.get("M") != str(spec[2]): bad.append("N・M")
    return ["環境の門：" + "・".join(bad)] * bool(bad) + ["環境の門の台本の名"] * (q.get("script") != "145_energy_run.py")
def full(p, M):
    """what is missing in the rows of the steps: names only"""
    o = []; k = [q.get("k") for q in p]
    if k != list(range(1, M + 1)): o.append(f"歩の行 {len(set(map(str, k)))}/{M}" + ("、重なり" if len(set(map(str, k))) < len(k) else ""))
    for n in KEYS + tuple("E_step." + e for e in ES):
        v = [((q.get("E_step") or {}).get(n[7:]) if n[0] == "E" else q.get(n)) for q in p]; a, b = sum(x is None for x in v), sum(x is not None and not number(x) for x in v); o += ([f"{n} 欠け {a}"] if a else []) + ([f"{n} NaN・無限大 {b}"] if b else [])
    return o
def table(p):
    o = {}
    if any(q[x] < 0 for q in p for x in ("q_mid", "q_end")): raise ValueError("a residual norm below zero: tol(n) is not a tolerance")      # row 9, as for st_E < 0
    for q in p: b, a, v = (q["E_step"][e] for e in ES); w, s = q["work"], q["dsurf"]; x = b + w - v - s; o[q["k"]] = dict(b=b, a=a, v=v, w=w, s=s, x=x, d=x - a, tol=2*q["q_mid"]*math.sqrt(2*q["st_E"]) + q["q_end"]*math.sqrt(2*max(x, 0.)) + 1e-13*(b + a + v + abs(w) + abs(s)))
    return o, {k: o[k + 1]["b"] - o[k]["a"] for k in o if k + 1 in o}
def judge(r, M, done, kind, broken=()):
    """(row of the table, word); broken: what damage() found"""
    try:
        p = steps(r); m = full(p, M) + list(broken)
        if not done: m.append("T まで終わらない")
        if not m and any(q["bad_w"] for q in p): m.append("落ちた点")
        if not m and kind == 2 and any(q["work"] for q in p): m.append("外力が消えていない")
        if m: return 1, f"{UNREAD}（{'、'.join(m)}）"
        o, j = table(p); S = lambda f: math.fsum(f(q) for q in o.values()); V, K, W, D = S(lambda q: q["v"]), S(lambda q: q["tol"]), S(lambda q: abs(q["w"])), S(lambda q: q["d"]); J = math.fsum(max(v, 0.) for v in j.values())
        out = [k for k in o if not o[k]["d"] >= -o[k]["tol"]]
        if out: k = min(out, key=lambda k: o[k]["d"] + o[k]["tol"]); return 2, f"歩の中で増える（{len(out)} 歩、始めは歩 {out[0]}、一番大きいのは歩 {k}：許しを引いて {-o[k]['d'] - o[k]['tol']:.2e}）"
        if not J <= V/1000 + K: k = max(j, key=j.get); return 3, f"継ぎ目で増える（散逸の {J/V if V else math.inf:.2e} 倍、一番大きいのは歩 {k} の後：{j[k]:.2e}）"
        if kind == 2:
            out = {k: o[k + 1]["b"] + o[k]["s"] - o[k]["b"] - o[k]["w"] - o[k]["tol"] for k in j}; out = {k: v for k, v in out.items() if not v <= 0}
            if out: k = max(out, key=out.get); return 4, f"増える（{len(out)} 歩、始めは歩 {min(out)}、一番大きいのは歩 {k}：{out[k]:.2e}）"
        if kind == 1 and not D <= V/100 + K: return 5, f"射影で失いすぎる（散逸の {D/V if V else math.inf:.2e} 倍）"
        if not V > 1e4*K: return 6, f"{UNREAD}（測りが効いていない）"
        if kind == 1 and not W > 1e4*K: return 7, f"{UNREAD}（荷重が働いていない：①の問題になっていない）"
        return 8, GOOD[kind]
    except Exception as e: return 9, f"{UNREAD}（表の穴：{type(e).__name__}）"
def controls(r, M, done, kind):
    """changed copies of the record itself; names of the ones that do not give their row"""
    n, _ = judge(r, M, done, kind); k = min(7, M//2); bad = []
    if n in (1, 9): return bad
    at = lambda c, k: next(q for q in c if q.get("k") == k); o, j = table(steps(r)); V, K = (math.fsum(q[x] for q in o.values()) for x in ("v", "tol"))
    if n != 2:
        c = copy.deepcopy(r); at(c, k)["E_step"]["after"] += o[k]["d"] + 2*o[k]["tol"]; bad += ["歩の中"] if judge(c, M, done, kind)[0] != 2 else []
        c = copy.deepcopy(r); at(c, k + 1)["E_step"]["before"] += 5*V/1000 + 2*K + max(-j[k], 0.); bad += ["継ぎ目"] if judge(c, M, done, kind)[0] != 3 else []
    c = copy.deepcopy(r); del at(c, k)["work"]; return bad + (["欠け"] if judge(c, M, done, kind)[0] != 1 else [])
def group(w, kind):
    """word of the set from {run: (row, word)} of its body"""
    low = [n for n, _ in w.values() if 2 <= n <= 5]; un = [x for x in w if w[x][0] in (0, 1, 6, 7, 9)]
    if low: m = min(low); t = {2: "歩の中で増える", 3: "継ぎ目で増える", 4: "増える", 5: "射影で失いすぎる"}; return t[m] + "：" + "／".join(f"{t[q]} {'・'.join(x for x in w if w[x][0] == q)}" for q in sorted(set(low))) + (f"／{UNREAD} {'・'.join(un)}" if un else "")
    if un: return "一部は読めない：" + "・".join(un)
    return {1: "この組では、仕事と散逸で説明できない増えは無い", 2: "この組では増えない"}[kind] if all(n == 8 for n, _ in w.values()) else "一部は読めない（表の穴）"
def side(r, M):
    """columns for the record only"""
    o, j = table(steps(r)); S = lambda x: math.fsum(o[k][x] for k in o); V, K = S("v"), S("tol"); q = {x["k"]: x for x in r}; g = lambda f: (lambda v: f"{v:.2e}")(f())
    def t(f):
        try: return g(f)
        except Exception: return "欠け"
    return [t(lambda: S("d")/V), t(lambda: math.fsum(max(x, 0.) for x in j.values())/V), t(lambda: V/K), t(lambda: math.fsum(abs(o[k]["w"]) for k in o)/K), t(lambda: max(abs(q[k]["E"] - o[k + 1]["b"]) for k in range(M))), t(lambda: q[M]["E"] - o[M]["a"]), t(lambda: max(abs(q[k][m]/q[0][m] - 1) for k in range(1, M + 1) for m in ("mass_L", "mass_H"))), t(lambda: q[M]["e_L"])]
HEAD = ["Σd/V", "Σmax(s,0)/V", "V/K", "W/K", "max|E−before|", "E(T)−after", "相の質量", "e_L(T)"]
def ended(L): return any(q.get("done") is True for q in L), any("stopped" in q for q in L)
def closed(dirs):
    """the mouth without values; returns the number of complete runs of each set"""
    man = manifests(); n = {}
    for kind in (1, 2):
        n[kind] = 0
        for part, runs in (("本体", BODY[kind]), ("記録だけ", MORE[kind])):
            for x, sp in runs.items():
                L = load(dirs, x)
                if L is None: print(f"組{kind} {part} {x}: 無い"); continue
                s, r = setting(x, sp, kind, L, man) + (gate(dirs, x, sp) if kind == 2 else []), recs(L); m = full(steps(r), sp[2]); z = [] if s else damage(x, sp, kind, L, man, dirs); d, st = ended(L); b = sum(bool(q.get("bad_w")) for q in steps(r)); w = kind == 2 and any(q.get("work") for q in steps(r))
                good = not (s or m or z or not d or st or b or w); n[kind] += good
                print(f"組{kind} {part} {x}: 設定 {'合う' if not s else '違う：' + ', '.join(s)}｜行 {len(steps(r))}/{sp[2]}｜欄 {'全部' if not m else '、'.join(m)}｜壊れ {'見ていない' if s else '、'.join(z) or '無し'}｜終わり {'T まで' if d else 'まだ・途中'}｜落ちた点 {'無し' if not b else '在り'}" + ("｜外力が消えていない" if w else "") + f" → {'そろっている' if good else 'そろっていない'}")
    print("そろっている：" + "、".join(f"組{k} {n[k]}/{len(BODY[k]) + len(MORE[k])}" for k in n)); return n
def refuse(why): print("開かない：" + why); return 3
def open_(given, kind, dirs, died=(), table_file=TABLE, tools_ok=None):
    if not given == TABLE_SHA == sha(table_file): return refuse("固定の表の SHA-256 が合わない")
    man = manifests(); runs = {**BODY[kind], **MORE[kind]}; D = {x: load(dirs, x) for x in runs}; why = [f"--died の {x} は組に無い" for x in died if x not in runs]
    for x, L in D.items():
        if L is None: why.append(f"{x} が無い"); continue
        s = setting(x, runs[x], kind, L, man) + (gate(dirs, x, runs[x]) if kind == 2 else []); d, st = ended(L); why += [f"{x} の設定が違う（{', '.join(s)}）"] if s else []
        if x in died and d: why.append(f"{x} は T まで終わっている（--died でない）")
        if not d and not st and x not in died: why.append(f"{x} が終わっていない")
    if why: return refuse("／".join(why))
    if not (tools() if tools_ok is None else tools_ok): return refuse("道具の行が外れた")
    w = {}; print(f"| 走り | 行 | 語 | {' | '.join(HEAD)} |\n|{' --- |'*(3 + len(HEAD))}"); T = {}
    for x in runs:
        r, M, d = recs(D[x]), runs[x][2], ended(D[x])[0]; z = damage(x, runs[x], kind, D[x], man, dirs); w[x] = judge(r, M, d, kind, z); c = [] if z else controls(r, M, d, kind)
        if c: w[x] = (0, f"{UNREAD}（道具：対照 {'・'.join(c)} が外れた）")
        T[x] = side(r, M) if w[x][0] not in (1, 9) else ["—"]*len(HEAD); print(f"| {x}{'' if x in BODY[kind] else '（記録だけ）'} | {w[x][0]} | {w[x][1]} | {' | '.join(T[x])} |")
    for t, c in ((HEAD[0], 0), (HEAD[1], 1)):
        for s in (("n24", "n36", "n48", "n60_run"), ("r1_24", "r1_36", "r1_48"), ("r1000_24", "r1000_36", "r1000_48")) if kind == 1 else (("f100_24", "f100_36"), ("f1000_24", "f1000_36")):
            e = []
            for a, b in zip(s, s[1:]):
                try: e.append("%.2f" % (math.log(float(T[a][c])/float(T[b][c]))/math.log(runs[b][1]/runs[a][1])))
                except (ValueError, ZeroDivisionError): e.append("—")
            print(f"記録だけ：{t} の、格子での縮みの傾き {'→'.join(s)}：{'、'.join(e)}")
    print(f"**組{'①②'[kind - 1]}の語**（中が軽い滴、T = .075）：{group({x: w[x] for x in BODY[kind]}, kind)}"); return 0
# ---- tool rows ----
def made(M=24, E0=.25, D=.0279, q=9.4e-11, loss=0., seam=0., work=.1, visc=1., front=False):
    """record made by hand: the kinetic energy falls by visc*D/M per step; loss, seam, work in units of D"""
    r, b = [dict(k=0, E=E0, mass_L=.2, mass_H=.8, e_L=0.)], E0
    for k in range(1, M + 1): v = visc*D/M; w = work*D/M; a = b + w - v - loss*D/M; r.append(dict(k=k, E=a, mass_L=.2, mass_H=.8, e_L=1e-3, bad_w=0., E_step=dict(before=b, after=a, visc=v), work=w, dsurf=0., q_mid=q, q_end=q, st_E=b)); b = a + seam*D*((k == 1) if front else 1/M)
    return r
def model(M=40, n=60, p=20, visc=1., gam=.3, force=.5, q=1e-10, eps=0., mis=False, seed=0, const=False):
    """small abstract step with random spaces: midpoint equation with residual q, reflection, projection with residual q, surface energy gam |c|^2 with the secant force, weights changed by eps at the seam"""
    import numpy as np
    g = np.random.default_rng(seed); W = g.random(n) + .5; y = g.standard_normal(n); y /= np.sqrt(y @ (W*y)); c = g.standard_normal(4)*.3; tau = .02; B = g.standard_normal((n, n)); A = B @ B.T/n*visc; Kc = g.standard_normal((4, n))/8; rec = [dict(k=0)]; E = lambda u: .5*float(u @ (W*u))
    if const: A = A*0; gam = force = 0.
    for k in range(1, M + 1):
        Zm = np.eye(n) if const else np.linalg.qr(np.c_[y + 1e-3*g.standard_normal(n), g.standard_normal((n, p))])[0]; Z1 = Zm if const else np.linalg.qr(np.c_[y + 1e-2*g.standard_normal(n), g.standard_normal((n, p))])[0]; f = force*g.standard_normal(n)
        G = np.diag(W) + tau/2*A + tau**2/2*gam*Kc.T @ Kc; rhs = W*y + tau/2*f - tau*gam*(Kc.T @ c); dual = lambda Z: (lambda e: e/np.sqrt(e @ np.linalg.solve(Z.T @ (W[:, None]*Z), e)))(g.standard_normal(Z.shape[1])); ym = Zm @ np.linalg.solve(Zm.T @ G @ Zm, Zm.T @ rhs - q*dual(Zm)); c1 = c + tau*Kc @ ym; x = 2*ym - y; y1 = Z1 @ np.linalg.solve(Z1.T @ (W[:, None]*Z1), Z1.T @ (W*x) - q*dual(Z1))
        rec.append(dict(k=k, bad_w=0., E_step=dict(before=E(y), after=E(y1), visc=float(tau*ym @ A @ ym)), work=float(tau*f @ ym)*(-1 if mis else 1), dsurf=float(gam*(c1 @ c1 - c @ c)), q_mid=q, q_end=q, st_E=E(ym))); W = W*(1 + eps*g.standard_normal(n)); y, c = y1, c1
    return rec
def write(d, x, kind, r=None, done=True, tail=(), **head):
    """a log in the form of the run scripts"""
    base, stop = manifests(); de, N, M, s = {**BODY[kind], **MORE[kind]}[x]; S = {f: base[f]["sha256_used"] for f in ("fastA.py", "fastpy.py", "r3t.py", "r3o2.py", "r3r_d.py", "r2space.py", "theta.py")}; script = "ts.py" if kind == 2 else next((f for f in ("tac.py", "ts.py", "tt.py", "tg.py") if x in stop[f]["runs"]), None); S.update({"ta.py": stop[script]["sha256_used"], "stop.py": stop["stop.py"]["sha256_used"]} if script else {"ta.py": base["setups/ta.py"]["sha256_used"]})
    h = dict(N=N, Nc=2*N//3, M=M, r=float(de), mmu=1., theta=.08, NTH=64*(2*N//3), CASE="tgs", WT="mass", WL=(1/de)/(1 + 1/de), SGM=.1, R=.26, center=[.5473 + s/N, .5119 + s/N], shift=s, T=.075, tau=.075/M, u0_L=.777, sha256=S, **(dict(force="none", driver=sha(DRIVER)) if kind == 2 else {})); h.update(head); h = {k: v for k, v in h.items() if v is not None}
    r = r or made(M, work=.1 if kind == 1 else 0., q=.01*.075/M/N**4); os.makedirs(f"{d}/{x}", exist_ok=True); L = [dict(head=h), dict(rec=r[0]), *([] if x == "n60_run" else [dict(lines=LINE(N, M), CQ=.01)]), *[dict(rec={**({} if x == "n60_run" or "stop" in q else dict(stop={**{k: v/2 for k, v in LINE(N, M).items()}, "curve_it": [1e-9, 1e-15], "theta_it": [[1e-9, 1e-14]]})), **q, "gain": .01}) for q in r[1:]], *tail, *([dict(done=done, secs=1.)] if done is not None else [])]; open(f"{d}/{x}/log", "w").write("".join(json.dumps(q) + "\n" for q in L))
    if kind == 2: sys.path.insert(0, STEP); import envgate; sys.path.pop(0); v = {k: str(z) for k, z in envgate.REQ.items()}; v.update(N=str(N), NC=str(2*N//3), NTH=str(64*(2*N//3)), M=str(M), RHO=f"1e{len(str(de)) - 1}"); json.dump(dict(script="145_energy_run.py", **envgate.look(v, {"RHO": v["RHO"]})[0]), open(f"{d}/{x}.145_energy_run.env.json", "w"))
def tools(show=True):
    out = []
    def row(name, got, want): out.append(got == want); show and print(f"{'ok ' if out[-1] else 'NO '} {len(out):2d} {name}：{got if out[-1] else f'{got}（出るべき：{want}）'}")
    J = lambda r, kind=1, done=True, M=None: judge(r, M or max(q["k"] for q in r), done, kind)[0]; C = copy.deepcopy
    ok, ok2 = model(), model(force=0.); o, _ = table(steps(ok)); lossy = J(ok)      # the random spaces of the model lose much in the projection: row 5 is its right row in set 1
    row("模型の正しい歩（残り 1e-10 つき）、組①：歩の中・継ぎ目を通り、失いすぎだけに当たる", lossy, 5); row("同、組②", J(ok2, 2), 8); row("模型の残りの向き 100 通りで、歩の中の線を外れる数", sum(J(model(seed=i, M=8, n=21, p=21, force=0.), 2) == 2 for i in range(100)), 0)
    b = C(ok); b[7]["E_step"]["after"] += o[7]["d"] + 2*o[7]["tol"]; row("模型の歩 7 の終わりを許しの 2 倍上げる", J(b), 2); b = C(ok2); b[7]["E_step"]["after"] -= 1e-3; b[8]["E_step"]["before"] -= 1e-3; row("減る列（歩 7 の終わりと歩 8 の始めを 1e-3 下げる）", J(b, 2), 8)
    row("模型の重みを継ぎ目で 1e-6 乱す、組②", J(model(eps=1e-6, force=0.), 2), 8); row("模型の仕事の符号を逆に書く", J(model(mis=True)), 2); row("模型の一様な場（粘性も力も無い）", J(model(const=True, q=1e-16), 2), 6)
    row("正しい列、組①", J(made()), 8); row("継ぎ目 .9/1000（始めに集める）", J(made(seam=.0009, front=True)), 8); row("継ぎ目 1.1/1000", J(made(seam=.0011)), 3); row("失いすぎ .9/100", J(made(loss=.009)), 8); row("失いすぎ 1.1/100", J(made(loss=.011)), 5); row("同、組②（線を当てない）", J(made(loss=.011, work=0.), 2), 8)
    row("間違った荷重が散逸の 3 倍を入れる、組①（見つけられない事の例）", J(made(work=3.)), 8); row("同、組②", J(made(work=3.), 2), 1); row("粘性を 1/10 に間違える（見つけられない事の例）", J(made(visc=.1)), 8); row("P-S の大きさ（E 107、散逸 1.5e-6）", J(made(M=320, E0=107., D=1.5e-6, q=3e-13, seam=.005, work=0.), 2), 6)
    w = made(q=.0279/1.5e4/(24*3*math.sqrt(.47)), work=.6); row("許しが散逸の 1/1.5 万で、荷重が散逸の .6 倍を入れる、組①（点検の A の例）", judge(w, 24, True, 1), (7, f"{UNREAD}（荷重が働いていない：①の問題になっていない）")); row("同じ荷重で許しが小さい（格子 24 の残り）", J(made(work=.6)), 8)
    k = lambda q: 24*(3*q*math.sqrt(.47)); row("散逸が許しの約 1.5 万倍", J(made(q=.0279/1.5e4/k(1.), work=2.)), 8); row("同 約 7 千倍", J(made(q=.0279/7e3/k(1.), work=2.)), 6); row("仕事が無い列を組①で", J(made(work=0.)), 7); row("①の走りに②の語は付かない（作り物 60 通りの語）", any(GOOD[2] in judge(made(q=q, work=w_, seam=g_), 24, True, 1)[1] for q in (9.4e-11, 5e-8, 1e-6) for w_ in (0., 1e-4, .1, .6, 3.) for g_ in (0., 5e-4, .01, -.01)), False)
    z = table([dict(k=1, E_step=dict(before=1., after=.4, visc=.3), work=.1, dsurf=.3, q_mid=1e-3, q_end=2e-3, st_E=2.)])[0][1]; row("手で数えた許し：2·1e-3·√4 ＋ 2e-3·√(2·.5) ＋ 1e-13·2.1 と、失う分 .1", (abs(z["tol"] - 6e-3 - 2.1e-13) < 1e-17, abs(z["d"] - .1) < 1e-15), (True, True))
    row("組②：言葉どおりの線の手前（1 歩の散逸の .95 倍の継ぎ目）／超えた所（1.05 倍）", [J(made(M=2400, seam=f/2400, work=0., front=True), 2) for f in (.95, 1.05)], [8, 4])
    row("組②：言葉どおりの線だけを外れる", J(made(M=2400, seam=.0009, work=0., front=True), 2), 4); row("格子 60 の大きさ（150 歩）で正しい", J(made(M=150, q=3.9e-13)), 8); row("同、継ぎ目 1.1/1000", J(made(M=150, q=3.9e-13, seam=.0011)), 3)
    for n, f in (("NaN", lambda b: b[5]["E_step"].update(after=math.nan)), ("無限大", lambda b: b[5].update(q_mid=math.inf)), ("鍵の欠け", lambda b: b[5].pop("dsurf")), ("E_step の欠け", lambda b: b[5].pop("E_step")), ("歩の抜け", lambda b: b.pop(5)), ("同じ歩が 2 度", lambda b: b.append(C(b[-1]))), ("落ちた点", lambda b: b[3].update(bad_w=1e-9))): b = made(); f(b); row(n, J(b, M=24), 1)
    row("途中で止まる", J(made(), done=False), 1); b = made(); b[3]["st_E"] = -1.; row("式が計算できない（それ以外）", J(b), 9)
    def neg(x, k, kind=1, v=-1e-12, **a): b = made(**a); b[k][x] = v; return judge(b, max(q["k"] for q in b), True, kind)[0], controls(b, max(q["k"] for q in b), True, kind)
    for x in ("q_mid", "q_end"): row(f"{x} が負：歩 1・7・8・24、組①と組②（語と対照）", [neg(x, k, kind, work=.1 if kind == 1 else 0.) for k in (1, 7, 8, 24) for kind in (1, 2)], [(9, [])]*8)
    row("q が負で、失いすぎも在る組②（行 8 で終わらない）", [neg(x, 5, 2, work=0., loss=3.)[0] for x in ("q_mid", "q_end")], [9, 9]); row("q が負で、継ぎ目・失いすぎも外れる組①（通らない）", [neg(x, 5, seam=g, loss=l)[0] == 8 for x in ("q_mid", "q_end") for g, l in ((.01, 0.), (0., .1))], [False]*4); row("q がちょうど 0 は読める", [neg(x, 5, v=0.) for x in ("q_mid", "q_end")], [(8, [])]*2)
    row("記録の写しの対照：正しい判定で外れ無し", controls(made(), 24, True, 1) + controls(made(M=6), 6, True, 1), []); b = made(); [q["E_step"].update({e: q["E_step"][e] - .006*.0279 for e in ("before", "after")}) for q in b[8:]]; row("歩 7 の後の継ぎ目が散逸の −.6 % の列（点検の B の例）：語と対照", (J(b), controls(b, 24, True, 1)), (8, [])); g = globals(); keep = g["judge"]; g["judge"] = lambda *a, **k: (8, "x"); row("同、いつも「通る」判定に替えた時", controls(made(), 24, True, 1), ["歩の中", "継ぎ目", "欠け"]); g["judge"] = keep
    G = lambda kind, **w: group({**{x: (8, "") for x in BODY[kind]}, **{x: (n, "") for x, n in w.items()}}, kind); row("組の語：全部 8 ①", G(1), "この組では、仕事と散逸で説明できない増えは無い"); row("全部 8 ②", G(2), "この組では増えない"); row("読めない 1 本", G(2, f100_24=6), "一部は読めない：f100_24"); row("増える・失いすぎ・読めないが混ざる", G(1, n24=5, n36=3, s60p=1), "継ぎ目で増える：継ぎ目で増える n36／射影で失いすぎる n24／読めない s60p"); row("荷重が働いていない 1 本（行 7）", G(1, r1_24=7), "一部は読めない：r1_24"); row("対照の外れ（行 0）だけ", G(1, n24=0), "一部は読めない：n24")
    t = tempfile.mkdtemp()
    try:
        def fresh():
            shutil.rmtree(t); os.makedirs(t); [write(t, x, kind) for kind in (1, 2) for x in {**BODY[kind], **MORE[kind]}]
        def say(f):
            q = io.StringIO()
            with contextlib.redirect_stdout(q): c = f()
            return c, q.getvalue()
        op = lambda kind=1, given=TABLE_SHA, **k: say(lambda: open_(given, kind, [t], tools_ok=k.pop("tools_ok", True), **k)); last = lambda s: s.strip().split("\n")[-1].split("：", 1)[1]
        fresh(); c, s = say(lambda: closed([t])); row("値を出さない口：全部そろった作り物", c, {1: 26, 2: 4}); row("同、出した字に値が無い（.777・エネルギーの数字・傾き）", any(v in s for v in ("777", "0.25", "e-0", ".0279")), False)
        c, s = op(); row("開く口、組①", (c, last(s)), (0, "この組では、仕事と散逸で説明できない増えは無い")); c, s = op(2); row("開く口、組②", (c, last(s)), (0, "この組では増えない"))
        write(t, "k48_12", 1, made(12, seam=.01)); c, s = op(); row("記録だけの走りが外れても、組の語は替わらない（走りの語は出る）", (last(s), "| k48_12（記録だけ） | 3 |" in s), ("この組では、仕事と散逸で説明できない増えは無い", True))
        write(t, "r1_48", 1, made(96, seam=.01)); row("本体の 1 本が外れる", last(op()[1]), "継ぎ目で増える：継ぎ目で増える r1_48"); fresh()
        no = lambda n, why, kind=1, **k: (lambda c, s: row(n, (c, why in s, "|" in s, s.count("\n")), (3, True, False, 1)))(*op(kind, **k))
        no("別の SHA-256 では開かない", "SHA-256", given="0"*64); p = t + "/other.md"; open(p, "w").write(open(TABLE).read() + " "); no("表が 1 字違えば開かない", "SHA-256", table_file=p); no("同、その表の SHA-256 を渡しても", "SHA-256", given=sha(p), table_file=p); no("道具の行が外れたら開かない", "道具の行", tools_ok=False)
        shutil.copy(t + "/r1000_24/log", t + "/n24/log"); no("密度比 1000 の記録を n24 の所に置く", "n24 の設定が違う（r, WL"); fresh(); shutil.copy(t + "/f100_24/log", t + "/n24/log"); no("外力なしの記録を組①に置く", "force"); fresh(); shutil.copy(t + "/n24/log", t + "/f100_24/log"); no("外力ありの記録を組②に置く", "force", 2); fresh()
        for n, x, h in (("標本の数が違う（NTH）", "n24", dict(NTH=2048)), ("歩の数が違う", "h36_9", dict(M=18)), ("ずらしが逆", "s36p", dict(shift=-.3)), ("中心が違う", "n24", dict(center=[.5, .5])), ("粘性の比が違う", "r1_24", dict(mmu=100.)), ("表面張力が違う", "r1_36", dict(SGM=.2)), ("設定の欄が無い", "n36", dict(T=None))): write(t, x, 1, **h); no(n, f"{x} の設定が違う"); fresh()
        write(t, "f100_24", 2, driver="0"*64); no("別の口で流した外力なしの走り", "driver", 2); fresh(); L = load([t], "n48"); L[0]["head"]["sha256"]["r3r_d.py"] = "0"*64; open(t + "/n48/log", "w").write("".join(json.dumps(q) + "\n" for q in L)); no("別の版の台本で流した走り", "sha256 r3r_d.py"); fresh(); L = [q for q in load([t], "n48") if "lines" not in q]; open(t + "/n48/log", "w").write("".join(json.dumps(q) + "\n" for q in L)); no("停止の線の行が無い走り", "stop lines"); fresh()
        e = t + "/f100_36.145_energy_run.env.json"; os.remove(e); no("環境の門の記録が無い", "f100_36 の設定が違う（環境の門の記録が無い", 2); c, s = say(lambda: closed([t])); row("値を出さない口：同", (c[2], "環境の門の記録が無い" in s), (3, True)); fresh()
        for n, k, v in (("環境の門：切れたセルの点の数", "NGCT", "16"), ("環境の門：置いてはいけない変数", "SG", "0"), ("環境の門：密度比", "RHO", "1e3"), ("環境の門：格子", "N", "24")): q = json.load(open(e)); q["values"][k] = v; json.dump(q, open(e, "w")); no(n, "環境の門", 2); fresh()
        q = json.load(open(e)); q["script"] = "ts.py"; json.dump(q, open(e, "w")); no("環境の門：別の台本の記録", "環境の門の台本の名", 2); fresh()
        def hurt(n, x, kind, f, why, env=False):
            """one broken place in the record of x: the closed mouth counts it out and names it, the open mouth gives row 1 and the set is not whole"""
            fresh(); p = t + (f"/{x}.145_energy_run.env.json" if env else f"/{x}/log"); L = [json.loads(l) for l in open(p)]; L = f(L) or L; open(p, "w").write("".join((q if isinstance(q, str) else json.dumps(q)) + "\n" for q in L)); c, s = say(lambda: closed([t])); e, u = op(kind); a, b = next(l for l in s.split("\n") if f" {x}: " in l), next((l for l in u.split("\n") if l.startswith(f"| {x} ") or l.startswith(f"| {x}（")), "")
            row(n, (c[kind], why in a, e, b.split(" | ")[1:2], why in b, last(u)), ({1: 26, 2: 4}[kind] - 1, True, 0, ["1"], True, f"一部は読めない：{x}" if x in BODY[kind] else "この組では、仕事と散逸で説明できない増えは無い"))
        S = lambda i, k, v: lambda L: L[i]["rec"]["stop"].update({k: v}); C1 = lambda i, k, v: lambda L: L[i]["rec"].update({k: v}); X = LINE(24, 24)      # line 1 = step 0, line 2 = stop lines, line k + 2 = step k
        hurt("B 停止の欄が 1 歩だけ無い", "n24", 1, lambda L: L[9]["rec"].pop("stop") and None, "停止の欄の欠け：curve・map・solve・theta"); hurt("B 停止の欄の 1 つが無い", "f1000_36", 2, lambda L: L[9]["rec"]["stop"].pop("theta") and None, "停止の欄の欠け：theta"); hurt("B 停止の欄が NaN", "r1_24", 1, S(9, "solve", math.nan), "停止の欄の欠け：solve")
        for k in X: hurt(f"B 停止の線を 1.001 倍で超える（{k}）", "n24", 1, S(9, k, 1.001*X[k]), f"停止の線を超える：{k}")
        fresh(); L = load([t], "n24"); [q["rec"]["stop"].update(X) for q in L if "stop" in q.get("rec", {})]; open(t + "/n24/log", "w").write("".join(json.dumps(q) + "\n" for q in L)); c, s = say(lambda: closed([t])); row("B 停止の線ちょうどは内", (c[1], last(op()[1])), (26, "この組では、仕事と散逸で説明できない増えは無い"))
        hurt("B lines の値が 1.001 倍", "r1000_24", 1, lambda L: L[2]["lines"].update(solve=1.001*X["solve"]), "停止の線の値（lines）"); hurt("B lines の値が 1 つ無い", "f100_24", 2, lambda L: L[2]["lines"].pop("map") and None, "停止の線の値（lines）")
        for k in SIDE: hurt(f"A 記録だけの欄 {k} が 1 歩だけ無い", "n36", 1, lambda L, k=k: L[9]["rec"].pop(k) and None, f"記録だけの欄 {k}"); hurt(f"A 記録だけの欄 {k} が NaN", "f100_36", 2, C1(9, k, math.nan), f"記録だけの欄 {k}")
        hurt("A 歩 0 の行が無い", "n24", 1, lambda L: L.pop(1) and None, "歩 0 の行"); hurt("A 歩 0 の行が 2 つ", "f100_24", 2, lambda L: L.insert(1, L[1]), "歩 0 の行"); hurt("A 歩 0 の欄が NaN", "f100_24", 2, C1(1, "E", math.nan), "記録だけの欄 E"); hurt("A 歩 0 の行が終わりに在る", "n24", 1, lambda L: L.append(L.pop(1)), "歩 0 の行")
        hurt("A 使わない欄が NaN", "s48p", 1, C1(9, "gain", math.nan), "数でない物：gain"); hurt("A 使わない欄の中の無限大（並びの中）", "f1000_24", 2, C1(9, "stop", {**{k: v/2 for k, v in LINE(24, 24).items()}, "theta_it": [[1e-9, math.inf]]}), "数でない物：stop"); hurt("A 使わない欄が null", "s60m", 1, C1(9, "gain", None), "数でない物：gain"); hurt("A n60_run の使わない欄が NaN", "n60_run", 1, C1(9, "gain", math.nan), "数でない物：gain")
        hurt("A 途中に書きかけの行", "n48", 1, lambda L: L.insert(9, '{"rec": {"k": 7, "E"'), "読めない行 1"); hurt("A 終わりの前に空の行", "f100_24", 2, lambda L: L.insert(-1, ""), "読めない行 1"); hurt("A 記録だけの走りの途中に書きかけの行（組の語は替わらない）", "t24", 1, lambda L: L.insert(9, '{"rec"'), "読めない行 1")
        hurt("C n60_run の頭の ta.py の SHA が違う", "n60_run", 1, lambda L: L[0]["head"]["sha256"].update({"ta.py": "0"*64}), "sha256 ta.py"); hurt("C n60_run の頭に ta.py の SHA が無い", "n60_run", 1, lambda L: L[0]["head"]["sha256"].pop("ta.py") and None, "sha256 ta.py")
        hurt("F 頭が 2 つ", "f1000_24", 2, lambda L: L.insert(1, L[0]), "頭が 2 つ"); hurt("F 頭が 2 つ（終わりに、別の設定の物）", "n24", 1, lambda L: L.append(dict(head=dict(N=36))), "頭が 2 つ"); hurt("F 組①の頭に driver", "r1_36", 1, lambda L: L[0]["head"].update(driver=sha(DRIVER)), "組①の頭に driver")
        hurt("F 環境の門に余分な変数", "f100_36", 2, lambda L: L[0]["values"].update(NEW="1"), "余分な鍵：NEW", True); hurt("F 環境の門に余分な欄", "f100_36", 2, lambda L: L[0].update(note="x"), "余分な鍵：note", True); hurt("F 環境の門の名指しに余分な変数", "f1000_24", 2, lambda L: L[0]["case"].update(CQ=".01"), "余分な鍵：CQ", True)
        fresh(); L = load([t], "f100_24"); L[9]["rec"]["q_mid"] = -1e-12; open(t + "/f100_24/log", "w").write("".join(json.dumps(q) + "\n" for q in L)); c, z = op(2); row("開く口：q_mid が負の歩が在る走り", (c, "| f100_24 | 9 |" in z, last(z)), (0, True, "一部は読めない：f100_24"))
        hurt("F 行が null", "n24", 1, lambda L: L.insert(9, None), "読めない行 1"); hurt("F 始めの行が null", "f100_24", 2, lambda L: L.insert(0, None), "読めない行 1"); hurt("F rec の中が null", "n24", 1, lambda L: L.insert(9, dict(rec=None)), "読めない行 1"); hurt("F 行が数", "r1_48", 1, lambda L: L.insert(9, 3), "読めない行 1"); hurt("F 使う欄が null", "f1000_24", 2, C1(9, "work", None), "work 欠け 1"); fresh()
        u = t + "/old"; write(u, "n24", 1); L = [q for q in load([u], "n24") if "lines" not in q]; open(u + "/n24/log", "w").write("".join(json.dumps(q) + "\n" for q in L)); row("別の置き場に同じ名の前の版が在る：始めの置き場の物を使う", last(say(lambda: open_(TABLE_SHA, 1, [t, u], tools_ok=True))[1]), "この組では、仕事と散逸で説明できない増えは無い"); c, s = say(lambda: open_(TABLE_SHA, 1, [u, t], tools_ok=True)); row("同、置き場の順が逆なら開かない", (c, "n24 の設定が違う" in s, "|" in s), (3, True, False)); fresh()
        shutil.rmtree(t + "/s60m"); no("1 本が無い", "s60m が無い"); fresh(); write(t, "f1000_36", 2, done=None); no("走りの途中", "f1000_36 が終わっていない", 2); write(t, "f1000_36", 2, done=False); no("試し（done = false）", "f1000_36 が終わっていない", 2); row("途中で落ちた走りを名指せば開き、「一部は読めない」", last(op(2, died=["f1000_36"])[1]), "一部は読めない：f1000_36")
        write(t, "f1000_36", 2, made(20, work=0.), done=False, tail=[dict(stopped=20)]); row("止まった走り（stopped の行）は名指さなくても行 1", last(op(2)[1]), "一部は読めない：f1000_36"); fresh(); no("終わった走りを --died で名指す", "終わっている", 2, died=["f100_24"]); no("組に無い名を --died で名指す", "組に無い", 2, died=["n24"])
        write(t, "f100_24", 2, made(24, work=.1)); c, s = say(lambda: closed([t])); row("値を出さない口：外力が消えていない走り", (c[2], "外力が消えていない" in s), (3, True)); b = made(); b[5]["E_step"]["visc"] = math.nan; write(t, "n24", 1, b); c, s = say(lambda: closed([t])); row("値を出さない口：NaN の数", (c[1], "E_step.visc NaN・無限大 1" in s), (25, True))
        open(t + "/n36/log", "a").write('{"rec": {"k": 5'); c, s = say(lambda: closed([t])); row("値を出さない口：書きかけの行", c[1], 24)
    finally: shutil.rmtree(t, ignore_errors=True)
    show and print(f"道具の行 {sum(out)}/{len(out)}"); return all(out)
def main(a):
    if a == ["--tools"]: return 0 if tools() else 1
    if a and a[0] == "--open":
        a = a[1:]; o = {}
        for f in ("--set", "--died"):
            if f in a: i = a.index(f); o[f] = a[i + 1]; del a[i:i + 2]
        if len(a) < 2 or o.get("--set") not in ("1", "2"): sys.exit(__doc__)
        q = io.StringIO()
        with contextlib.redirect_stdout(q): t = tools()
        print(q.getvalue().strip().split("\n")[-1]); return open_(a[0], int(o["--set"]), a[1:], [x for x in o.get("--died", "").split(",") if x], tools_ok=t)
    if not a or a[0].startswith("--"): sys.exit(__doc__)
    closed(a); return 0
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
