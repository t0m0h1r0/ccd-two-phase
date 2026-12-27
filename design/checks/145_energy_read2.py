"""Second reader of the energy measurement, written from the words of 145_energy_LINES.md alone (version 2, SHA-256 = TABLE below); what the words leave open is fixed in 145_energy_read2.md.
145_energy_read2.py [--set 1|2] PLACE ...                                    : closed look (default): settings, number of rows, gaps, NaN, end. Prints no measured value and no word of the table.
145_energy_read2.py --tools                                                 : examples with known answers.
145_energy_read2.py --open SHA --table FILE --set 1|2 [--fell RUN=WHY] PLACE ... : words and tables. Opens nothing unless the table, the set, the settings, the number of runs and the ends all agree and every example passes.
PLACE holds the folders RUN/log. --fell names a run that ended without an end line (the reason is printed; row 1). Standard library only."""
import contextlib, copy, hashlib, io, json, math, os, shutil, sys, tempfile
from decimal import Decimal as Q, getcontext

TABLE = "bd657dca920261ae8feb61cc404c92f470ef5c66f831c8b162a155b8024835cf"
T_END, RADIUS, CENTRE, GAMMA, BAND, CQ = .075, .26, (.5473, .5119), .1, .08, .01

# ---- section 2: sets and runs -------------------------------------------------------------------------------------------------------------
DRIVER = dict(ta="21a80053bafa7563f30882bcb5d529e6d78aefc1108465c2f5ecd511d1fc9ee3", tac="23f687a96cba62df17b096133768337538774e97d0f64a8b057e4314870b83e2", ts="7ae70b1543da876375cdb20cfedab1a6653b3315c18b7c2a9c36a3184ec74b5b",
              tt="4c5adf348103d68ef156706555241588593a5e1c3f3c1290ceda8e11db346083", tg="608889604eb81d7212b6378f0b2769e7b48087724d0bdc25329a29213c82acdf")
STOP_PY = "fd91f0a4b282cfb90862d7be8f080c0b71fc7e325dc0424dab6fb9ccfccb2709"      # setups/stop_tau_h4/stop.py
NO_LOAD = "e7ab30ce139aa348c6879de2e2ba436afd6567b2f13b4803a793c9935be35f9b"      # 145_energy_run.py at the commit of the table
SCHEME = {"fastA.py": ("8e289adfbe029fda83afcd91b718ea607c26331c325ba295b90f77bfea94e380", "af0f38bd29440793de20b95acfec9893658bef34114784891654268cc0c20063"), "fastpy.py": ("e8f24af7364df1de4f7e5fb1928401069a1997260f20d8b140db6c6dd10e24e6", "51b0b8878f22e01fd12a512dc16eff5ebdffa16f6236149a4754c633f08a6ae3"),
          "r3t.py": ("d67a98b2d88d8d742bca500c45438c983752f58d7f063f407734728f839a24a0",), "r3o2.py": ("1ff1ebe89e5bd4019b914945d392de981828be258cea6cc9b1eda65b6808e36b", "2f13d22fb408649f2defa6045ee435333269f3e244185778908f12761a11a965"),
          "r3r_d.py": ("1655e5f924594f91a7ad645051bbfbfe6c211e8aa049c5d72f36b9ad8ce4afbb", "e3e3cd33456a9a2c72a661bff4f74c31b8174d4b485318f78904f4bb87187b3e"), "r2space.py": ("6e90fd310b5b17a0cf1479cecd2568292647f04a42bd3c7e05ea6a6f97d04412", "5533798164d5cb55516412537326e8648e7ce9ab0660ae0e4961c3f170fe8f92"),
          "theta.py": ("521c204f148962763e38c70c04c12848106690b96b9b45f307fce39e87756a2a",)}      # copy in the repository / script of the runs (crest/step/MANIFEST.json)
FULL = {24: 24, 36: 54, 48: 96, 60: 150}; RUNS = {}
def _add(name, group, main, r, N, M, shift, driver): RUNS[name] = dict(group=group, main=main, r=float(r), N=N, M=M, shift=shift, driver=driver)
for _n, _N in (("n24", 24), ("n36", 36), ("n48", 48)): _add(_n, 1, True, 100, _N, FULL[_N], 0., "tac")
_add("n60_run", 1, True, 100, 60, 150, 0., "ta")
for _r in (1, 1000):
    for _N in (24, 36, 48): _add(f"r{_r}_{_N}", 1, True, _r, _N, FULL[_N], 0., "ts")
for _N in (36, 48, 60): _add(f"s{_N}p", 1, True, 100, _N, FULL[_N], .3, "ts"); _add(f"s{_N}m", 1, True, 100, _N, FULL[_N], -.3, "ts")
for _M in (12, 24, 48): _add(f"t{_M}", 1, False, 100, 48, _M, 0., "tt"); _add(f"k48_{_M}", 1, False, 1000, 48, _M, 0., "tg")
for _N, _M in ((24, 6), (24, 12), (24, 48), (36, 9)): _add(f"h{_N}_{_M}", 1, False, 100, _N, _M, 0., "tg")
for _r in (100, 1000):
    for _N in (24, 36): _add(f"f{_r}_{_N}", 2, True, _r, _N, FULL[_N], 0., "ts")
FAMILIES = {1: (("n24", "n36", "n48", "n60_run"), ("r1_24", "r1_36", "r1_48"), ("r1000_24", "r1000_36", "r1000_48")), 2: (("f100_24", "f100_36"), ("f1000_24", "f1000_36"))}
def names(group, main=None): return [n for n, c in RUNS.items() if c["group"] == group and main in (None, c["main"])]

# ---- reading a record ---------------------------------------------------------------------------------------------------------------------
def number(v): return isinstance(v, (int, float)) and not isinstance(v, bool)
def leaves(v, path=""):
    if isinstance(v, dict):
        for k, w in v.items(): yield from leaves(w, f"{path}.{k}" if path else str(k))
    elif isinstance(v, (list, tuple)):
        for w in v: yield from leaves(w, path)
    else: yield path, v
def load(path):
    """log -> head, rows (in the order of the file), lines, end marks. A line that is not JSON is counted, not interpreted."""
    o = dict(heads=[], rows=[], lines=[], cq=None, done=[], stopped=0, trial=False, broken=0)
    with open(path, encoding="utf-8") as f:
        for l in f:
            if not l.strip(): continue
            try: d = json.loads(l)
            except ValueError: o["broken"] += 1; continue
            if not isinstance(d, dict): o["broken"] += 1; continue
            if "head" in d: o["heads"].append(d["head"])
            elif "rec" in d: o["rows"].append(d["rec"])
            elif "lines" in d: o["lines"].append(d["lines"]); o["cq"] = d.get("CQ")
            elif "stopped" in d: o["stopped"] += 1
            elif "done" in d: o["done"].append(d["done"]); o["trial"] |= "trial" in d
            else: o["broken"] += 1
    return o
def close(a, b, tol=1e-12): return number(a) and math.isfinite(a) and abs(a - b) <= tol*max(1e-300, abs(a), abs(b))
def stop_lines(c):
    u = CQ*(T_END/c["M"])/c["N"]**4; return dict(curve=min(1e-13*RADIUS, u), solve=u, theta=u/(2*math.sqrt(2*math.pi*RADIUS)), map=min(8.9e-16, u))
def settings(name, rec):
    """names of the settings that differ from section 1 and 2 of the table (empty: agree)."""
    c = RUNS[name]; bad = []
    if len(rec["heads"]) != 1 or not isinstance(rec["heads"][0], dict): return ["head"]
    h = rec["heads"][0]; r, N, M = c["r"], c["N"], c["M"]
    want = dict(N=N, Nc=2*N//3, M=M, r=r, mmu=1., theta=BAND, NTH=64*(2*N//3), WL=(1/r)/(1/r + 1), SGM=GAMMA, R=RADIUS, T=T_END, tau=T_END/M)
    bad += [k for k, v in want.items() if not close(h.get(k), v)] + [k for k, v in dict(CASE="tgs", WT="mass").items() if h.get(k) != v]
    if not (number(h.get("shift")) and abs(h["shift"] - c["shift"]) <= 1e-12): bad.append("shift")
    ctr = h.get("center"); bad += [] if isinstance(ctr, list) and len(ctr) == 2 and all(close(a, b + c["shift"]/N) for a, b in zip(ctr, CENTRE)) else ["center"]
    sha = h.get("sha256") if isinstance(h.get("sha256"), dict) else {}
    if sha.get("ta.py") != DRIVER[c["driver"]]: bad.append("sha256:ta.py")
    bad += [f"sha256:{f}" for f, ok in SCHEME.items() if sha.get(f) not in ok]
    if name == "n60_run":      # the only run with the former fixed stop lines
        if "stop.py" in sha or rec["lines"] or rec["cq"] is not None: bad.append("stop lines")
    else:
        w = stop_lines(c); ln = rec["lines"][0] if len(rec["lines"]) == 1 and isinstance(rec["lines"][0], dict) else {}
        if sha.get("stop.py") != STOP_PY or not close(rec["cq"], CQ) or set(ln) != set(w) or not all(close(ln[k], w[k], 1e-9) for k in w): bad.append("stop lines")
    if c["group"] == 2: bad += [k for k, v in dict(force="none", driver=NO_LOAD).items() if h.get(k) != v]
    elif "force" in h or "driver" in h: bad.append("force")
    if rec["trial"]: bad.append("trial")
    return bad
ENV_UNSET = "CQ DEEP TH SGM NG NONORMAL FQ FV LS SG MUL OFF UDIR R2SEED STIFFREC EXT FCURVE SWAP Q0 QF NST TAG CASE3 PLACE UPRIME CTRL CREST_STEP CREST_STOP DIAG BLK".split()
def gate(name, place):
    """section 5: record of the environment gate beside a run of set 2; differences by name."""
    p = os.path.join(place, f"{name}.145_energy_run.env.json"); c = RUNS[name]
    if not os.path.isfile(p): return ["環境の門の記録が無い"]
    try:
        with open(p, encoding="utf-8") as f: d = json.load(f)
        v, case = dict(d["values"]), dict(d["case"])
    except (ValueError, KeyError, TypeError): return ["環境の門の記録が読めない"]
    def same(a, b):
        try: return float(a) == float(b)
        except (TypeError, ValueError): return str(a) == str(b)
    want = dict(NGQ=12, NGCT=24, CASE="tgs", WT="mass", PAD=1, XCROSS=1, R2DROPN=1, FINALPROJ="ne", R2ETA=0, RV=1, RHO=c["r"], N=c["N"], NC=2*c["N"]//3, M=c["M"], NTH=64*(2*c["N"]//3))
    bad = [f"env:{k}" for k, w in want.items() if not same(v.get(k), w)] + [f"env:{k}" for k in ENV_UNSET if v.get(k) != "unset"]
    if v.get("SHIFT") != "unset" and not same(v.get("SHIFT"), 0): bad.append("env:SHIFT")
    if set(case) - {"RHO"} or ("RHO" in case and not same(case["RHO"], c["r"])): bad.append("env:case")
    return bad + ([] if d.get("script") == "145_energy_run.py" else ["env:script"])

# ---- section 4, row 1 ----------------------------------------------------------------------------------------------------------------------
STEP = (("E_step", "before"), ("E_step", "after"), ("E_step", "visc"), ("work",), ("dsurf",), ("q_mid",), ("q_end",), ("st_E",), ("bad_w",)); STATE = (("E",), ("mass_L",), ("mass_H",))
def get(row, path):
    for k in path:
        if not isinstance(row, dict) or k not in row: raise KeyError(".".join(path))
        row = row[k]
    return row
def faults(name, rec, fell=None):
    """reasons of row 1, by name of the field and step; no value."""
    c = RUNS[name]; M = c["M"]; o = []; rows = rec["rows"]
    if fell: o.append(f"T まで終わらない（訳：{fell}）")
    elif rec["stopped"] or rec["done"] != [True]: o.append("T まで終わらない")
    if rec["broken"]: o.append(f"読めない行 {rec['broken']} 行")
    ks = [r.get("k") if isinstance(r, dict) else None for r in rows]
    if ks != list(range(M + 1)) or any(isinstance(k, bool) for k in ks):
        miss = [k for k in range(M + 1) if k not in ks]; twice = sorted({k for k in ks if isinstance(k, int) and ks.count(k) > 1}); o.append(f"歩の行：抜け {len(miss)}、重なり {len(twice)}、行の数 {len(rows)}／{M + 1}")
    lacking, odd = {}, {}
    for r in rows:
        if not isinstance(r, dict): continue
        need = STATE + (STEP if r.get("k") != 0 else ()) + ((("e_L",),) if c["group"] == 1 else ()) + (tuple(("stop", k) for k in ("curve", "solve", "theta", "map")) if r.get("k") != 0 and name != "n60_run" else ())
        for p in need:
            try: v = get(r, p)
            except KeyError: lacking.setdefault(".".join(p), []).append(r.get("k")); continue
            if not number(v): lacking.setdefault(".".join(p), []).append(r.get("k"))
        for p, v in leaves(r):
            if (number(v) and not math.isfinite(v)) or (isinstance(v, str) and v.strip().lower().lstrip("+-") in ("nan", "inf", "infinity")): odd.setdefault(p, []).append(r.get("k"))
    show = lambda d: "、".join(f"{k}（{len(v)} 行、始めは歩 {v[0]}）" for k, v in d.items())
    if lacking: o.append("鍵の欠け：" + show(lacking))
    if odd: o.append("NaN・無限大：" + show(odd))
    if lacking or odd or not all(isinstance(r, dict) for r in rows): return o
    st = [r for r in rows if r["k"] != 0]
    for k in [r["k"] for r in st if r["bad_w"] != 0][:1]: o.append(f"落ちた点が在る（始めは歩 {k}）")
    for k in [r["k"] for r in st if c["group"] == 2 and r["work"] != 0][:1]: o.append(f"組②なのに work が 0 でない（始めは歩 {k}）")
    if name != "n60_run":
        w = stop_lines(c); w["map"] = max(w["map"], 8.9e-16)
        for k in [r["k"] for r in st if any(r["stop"][q] > w[q]*(1 + 1e-9) for q in w)][:1]: o.append(f"停止の線に届いていない（始めは歩 {k}）")
    return o

# ---- section 3: quantities and lines -------------------------------------------------------------------------------------------------------
def measure(rows):
    """rows 0..M -> the quantities of section 3 and the columns that are recorded only. blind = the steps with a negative st_E, q_mid or q_end: no allowance there (tol = K = nan), so no line that needs it is judged, and row 8 (all steps confirmed) cannot hold."""
    s = rows[1:]; M = len(s); b, a, v = ([r["E_step"][k] for r in s] for k in ("before", "after", "visc")); w, g, qm, qe, se = ([r[k] for r in s] for k in ("work", "dsurf", "q_mid", "q_end", "st_E")); I = range(M); blind = [i + 1 for i in I if min(qm[i], qe[i], se[i]) < 0]; sure = [i for i in I if i + 1 not in blind]
    d = [b[i] + w[i] - v[i] - g[i] - a[i] for i in I]
    tol = [math.nan if i + 1 in blind else 2*qm[i]*math.sqrt(2*se[i]) + qe[i]*math.sqrt(2*max(b[i] + w[i] - v[i] - g[i], 0.)) + 1e-13*(b[i] + a[i] + v[i] + abs(w[i]) + abs(g[i])) for i in I]
    seam = [b[i + 1] - a[i] for i in range(M - 1)]; f = math.fsum; V, K, W = f(v), f(tol), f(map(abs, w)); up = f(max(x, 0.) for x in seam); E = [r["E"] for r in rows]
    known = not blind
    return dict(M=M, blind=blind, d=d, tol=tol, s=seam, V=V, K=K, W=W, up=up, lost=f(d),
                over_step=[i + 1 for i in sure if not d[i] >= -tol[i]], over_seam=known and not up <= V/1000 + K, over_word=[i + 1 for i in sure if i < M - 1 and not b[i + 1] + g[i] <= b[i] + w[i] + tol[i]], over_loss=known and not f(d) <= V/100 + K,
                weak=V <= 1e4*K, idle=W <= 1e4*K, seen=(len(sure), len(seam)),
                E_gap=max(E[n] - b[n] for n in I), E_end=E[M] - a[-1], mL=max(abs(r["mass_L"]/rows[0]["mass_L"] - 1) for r in rows), mH=max(abs(r["mass_H"]/rows[0]["mass_H"] - 1) for r in rows))
def row_of(group, q, M):
    """section 4, from the top, the first row that holds (rows 2 to 9)."""
    if q["over_step"]: return 2
    if q["over_seam"]: return 3
    if group == 2 and q["over_word"]: return 4
    if group == 1 and q["over_loss"]: return 5
    if q["weak"]: return 6
    if group == 1 and q["idle"]: return 7
    if q["seen"] == (M, M - 1) and all(map(math.isfinite, (q["V"], q["K"], q["W"], q["up"], q["lost"]))): return 8
    return 9
def judge(name, rec, fell=None):
    c = RUNS[name]; why = faults(name, rec, fell)
    if why: return dict(row=1, why=why, q=None)
    q = measure(rec["rows"])
    if not all(math.isfinite(x) for x in (*q["d"], *q["s"], q["V"], q["W"], q["up"], q["lost"], *(() if q["blind"] else (*q["tol"], q["K"])))): return dict(row=1, why=["NaN・無限大：歩の行から作った量"], q=None)
    return dict(row=row_of(c["group"], q, c["M"]), why=[f"許しの式の欄（st_E・q_mid・q_end）が負で、線を確かめられない歩：{q['blind']}"] if q["blind"] else [], q=q)
def controls(name, rec, base, judge=judge):
    """section 5: one step of a copy in memory is changed; the names of the controls that do not give their row. base = the result before the change."""
    if base["row"] == 1: return []      # already unreadable for a named reason: nothing to compare
    M = RUNS[name]["M"]; k = min(7, M//2); q = base["q"]; bad = []
    def with_change(change): r = copy.deepcopy(rec); change(r["rows"]); return judge(name, r)
    def up_after(R): R[k]["E_step"]["after"] += q["d"][k - 1] + 2*q["tol"][k - 1]
    def up_before(R): R[k + 1]["E_step"]["before"] += 5*q["V"]/1000 + 2*q["K"] + max(-q["s"][k - 1], 0.)
    if base["row"] != 2 and not q["blind"]:      # without K the size of the two raises is not defined
        a = with_change(up_after); bad += [] if a["row"] == 2 and a["q"]["over_step"] == [k] else [f"歩 {k} の after を上げる → 行 2"]
        bad += [] if with_change(up_before)["row"] == 3 else [f"歩 {k + 1} の before を上げる → 行 3"]
    bad += [] if with_change(lambda R: R[k].pop("work"))["row"] == 1 else [f"歩 {k} の work を消す → 行 1"]
    return bad

# ---- words ---------------------------------------------------------------------------------------------------------------------------------
WORD = {0: "読めない（道具）", 1: "読めない（走り）", 2: "歩の中で増える", 3: "継ぎ目で増える", 4: "増える", 5: "射影で失いすぎる", 6: "読めない（測りが効いていない）", 7: "読めない（荷重が働いていない：①の問題になっていない）", 9: "読めない（表の穴。ユーザーへ上げる）"}
def word(group, row): return WORD.get(row) or {1: "仕事と散逸で説明できない増えは無い", 2: "この走りでは増えない"}[group]
def group_word(group, rows):
    """rows: {main run: row}; the word of the set, never a majority."""
    if sorted(rows) != sorted(names(group, True)): raise ValueError("not the main runs of the set")
    hit = sorted({r for r in rows.values() if 2 <= r <= 5}); dark = [n for n, r in rows.items() if r in (0, 1, 6, 7, 9)]; tell = lambda ns: "、".join(f"{n}＝{word(group, rows[n])}" for n in ns)
    if hit: return "あ", word(group, hit[0]) + "（" + tell([n for h in hit for n in rows if rows[n] == h]) + ("／読めない走り：" + tell(dark) if dark else "") + "）"
    if dark: return "い", "一部は読めない（" + tell(dark) + "）"
    if all(r == 8 for r in rows.values()): return "う", {1: "この組では、仕事と散逸で説明できない増えは無い", 2: "この組では増えない"}[group]
    raise ValueError("a row outside the table")
def label(name): c = RUNS[name]; return f"中が軽い滴{'〔この走りは同じ密度〕' if c['r'] == 1 else ''}、密度比 {c['r']:g}、格子 {c['N']}、歩 {c['M']}" + (f"、ずらし {c['shift']:+g} マス" if c["shift"] else "") + "、T = .075"

# ---- the two entries ----------------------------------------------------------------------------------------------------------------------
def version():
    with open(os.path.abspath(__file__), "rb") as f: return hashlib.sha256(f.read()).hexdigest()
def find(group, places, fell=()):
    """for every run of the set: the one record whose settings agree. {name: (place, rec)}, {name: why not}"""
    got, no = {}, {}
    for n in names(group):
        ok, why = [], []
        for i, p in enumerate(places, 1):
            if not os.path.isfile(os.path.join(p, n, "log")): continue
            rec = load(os.path.join(p, n, "log")); bad = settings(n, rec) + (gate(n, p) if group == 2 else [])
            if bad: why.append(f"置き場 {i}：合わない設定 {'・'.join(bad)}")
            else: ok.append((i, rec))
        if len(ok) != 1: no[n] = ("記録が無い" if not why else "／".join(why)) if not ok else f"設定の合う記録が {len(ok)} つ在る"; continue
        ended = bool(ok[0][1]["done"] or ok[0][1]["stopped"])
        if ended == (n in fell): no[n] = "終わりの行が在るのに --fell に挙げた" if ended else "終わりの行が無い（途中か、落ちた。落ちたと確かめたら --fell で訳を渡す）"; got[n] = ok[0]; continue
        got[n] = ok[0]
    return got, no
def closed(groups, places):
    print(f"読みの台本 {version()}（値は出さない）"); good = True
    for g in groups:
        got, no = find(g, places); print(f"組{'①②'[g - 1]}：{len(names(g))} 本のうち、開ける形の物 {len(set(got) - set(no))} 本")
        for n in names(g):
            if n in got: i, rec = got[n]; f = faults(n, rec); head = f"置き場 {i}、設定は表と合う、歩の行 {sum(1 for r in rec['rows'] if isinstance(r, dict) and r.get('k') != 0)}／{RUNS[n]['M']}"
            print(f"  {n:9s} " + (head + "、" + ("；".join(([no[n]] if n in no else []) + f) or "欠け・NaN 無し、T まで") if n in got else no[n])); good &= n in got and n not in no and not f
    return good
def fmt(x): return f"{x:.3e}" if x is not None and math.isfinite(x) else "—"
def ratio(a, b): return a/b if b else None
def opened(sha, table, group, places, fell):
    """returns the text, or raises Refused before any value is used."""
    try:
        with open(table, "rb") as f: real = hashlib.sha256(f.read()).hexdigest()
    except OSError: raise Refused("固定の表のファイルが無い")
    if not sha == real == TABLE: raise Refused("固定の表の SHA-256 が合わない")
    if group not in (1, 2): raise Refused("組は 1 か 2")
    if set(fell) - set(names(group)): raise Refused("--fell の名がこの組に無い")
    got, no = find(group, places, fell)
    if no or len(got) != len(names(group)): raise Refused("1 本も開かない：\n" + "\n".join(f"  {n}：{w}" for n, w in no.items()))
    return report(group, {n: rec for n, (_, rec) in got.items()}, fell)
class Refused(Exception): pass
def report(group, recs, fell=(), judge=judge):
    fell = dict(fell); res = {}; L = [f"読みの台本 {version()}、固定の表 {TABLE}", f"組{ {1: '①（外力あり）', 2: '②（外力なし）'}[group] }。どの語も「要件 (M4) を満たした」ではない。(M3) は、今の版では決めた合格の条件を満たさない。"]
    for n, rec in recs.items():
        a = judge(n, rec, fell.get(n)); bad = controls(n, rec, a, judge)
        res[n] = dict(row=0, why=["外れた対照：" + "、".join(bad)], q=a["q"]) if bad else a
    for main, t in ((True, "本体"), (False, "記録だけ（組の語に入れない）")):
        if names(group, main): L.append(f"[{t}]")
        for n in names(group, main):
            a = res[n]; q = a["q"]; at = f"（外れた歩：{q['over_step'] if a['row'] == 2 else q['over_word']}）" if a["row"] in (2, 4) else ""; L.append(f"  {n:9s} 行 {a['row']} {word(group, a['row'])}{at}（{label(n)}）" + ("：" + "；".join(a["why"]) if a["why"] else ""))
    k, t = group_word(group, {n: res[n]["row"] for n in names(group, True)}); c = [RUNS[n] for n in names(group, True)]
    L.append(f"[組の語] {k}：{t}（中が軽い滴、密度比 {'・'.join(f'{r:g}' for r in sorted({x['r'] for x in c}))}〔1 は同じ密度〕、格子 {'・'.join(str(N) for N in sorted({x['N'] for x in c}))}、T = .075）" if group == 1 else f"[組の語] {k}：{t}（中が軽い滴、密度比 100・1000、格子 24・36、T = .075）")
    L.append("[記録だけ。合否にしない]\n  走り       Σd/V       Σmax(s,0)/V V/K        W/K        max(E(n)-before(n+1)) E-after(T) |mass_L| |mass_H|" + ("  e_L(T)  e_L(最大)" if group == 1 else ""))
    for n, a in res.items():
        q = a["q"]
        if q is None: L.append(f"  {n:9s} 読めない（行 {a['row']}）"); continue
        L.append(f"  {n:9s} " + " ".join(fmt(x) for x in (ratio(q["lost"], q["V"]), ratio(q["up"], q["V"]), ratio(q["V"], q["K"]), ratio(q["W"], q["K"]), q["E_gap"], q["E_end"], q["mL"], q["mH"])) + (f" {fmt(recs[n]['rows'][-1]['e_L'])} {fmt(max(r['e_L'] for r in recs[n]['rows']))}" if group == 1 else ""))
    L.append("  格子での縮み（粗い方 ÷ 細かい方、〔 〕は格子の比の何乗か）")
    for fam in FAMILIES[group]:
        for a, b in zip(fam, fam[1:]):
            if res[a]["q"] and res[b]["q"]: L.append(f"  {a} → {b}：" + "、".join(f"{t} {shrink(res[a]['q'][k]/res[a]['q']['V'], res[b]['q'][k]/res[b]['q']['V'], RUNS[b]['N']/RUNS[a]['N'])}" for t, k in (("Σd/V", "lost"), ("Σmax(s,0)/V", "up")) if res[a]["q"]["V"] and res[b]["q"]["V"]))
    return "\n".join(L), {n: a["row"] for n, a in res.items()}, k
def shrink(a, b, h): return f"{a/b:.2f}〔{math.log(a/b)/math.log(h):.2f}〕" if a > 0 and b > 0 else "—"

def main(a):
    if a == ["--tools"]: return 0 if tools() else 1
    places, o, fell = [], {}, {}; it = iter(a)
    for x in it:
        if x == "--fell": n, _, w = next(it, "").partition("="); fell[n] = w.strip()
        elif x in ("--open", "--table", "--set"): o[x] = next(it, "")
        elif x.startswith("--"): print(__doc__); return 2
        else: places.append(x)
    if not places or o.get("--set", "1") not in ("1", "2"): print(__doc__); return 2
    if "--open" not in o:
        if fell or "--table" in o: print(__doc__); return 2
        return 0 if closed((int(o["--set"]),) if "--set" in o else (1, 2), places) else 1
    if not {"--set", "--table"} <= set(o) or not all(fell.values()): print("開かない：--table・--set と、--fell の訳が要る"); return 2
    if not tools(quiet=True): print("開かない：道具の行が外れている（行 0）"); return 3
    try: print(opened(o["--open"], o["--table"], int(o["--set"]), places, fell)[0]); return 0
    except Refused as e: print(f"開かない：{e}"); return 3

# ---- examples with known answers -----------------------------------------------------------------------------------------------------------
def made_head(name, **ch):
    c = RUNS[name]; r, N, M = c["r"], c["N"], c["M"]; sha = {"ta.py": DRIVER[c["driver"]], **{f: v[-1] for f, v in SCHEME.items()}}
    h = dict(N=N, Nc=2*N//3, M=M, r=r, mmu=1., theta=.08, NTH=64*(2*N//3), CASE="tgs", WT="mass", WL=1/(1 + r), SGM=.1, R=.26, center=[.5473 + c["shift"]/N, .5119 + c["shift"]/N], shift=c["shift"], T=.075, tau=.075/M, u0_L=.3, smin0=.01, sha256=sha)
    if name != "n60_run": sha["stop.py"] = STOP_PY
    if c["group"] == 2: h.update(force="none", driver=NO_LOAD)
    h.update(ch); return h
def made(name, d=None, s=None, visc=None, work=None, dsurf=None, q=(1e-13, 1e-13), start=.25):
    """a record in the form of the run script with chosen d(n), s(n), visc(n), work(n), dsurf(n) (dictionaries: step -> value; the rest has the defaults). Never a real value."""
    c = RUNS[name]; M = c["M"]; d, s, visc, work, dsurf = (x or {} for x in (d, s, visc, work, dsurf)); b = start; lim = stop_lines(c); rows = [dict(k=0, e_L=.01, e_H=.01, mass_L=.21, mass_H=.79, E=start, mom=[0., 0.])]
    for n in range(1, M + 1):
        v, w, g, x = visc.get(n, 1e-3), work.get(n, 0. if c["group"] == 2 else 2e-3), dsurf.get(n, 1e-4), d.get(n, 2e-6); a = b + w - v - g - x
        rows.append(dict(k=n, **({} if name == "n60_run" else dict(stop={**{z: .5*lim[z] for z in lim}, "curve_it": [1.], "theta_it": [[1.]]})), e_L=.01 + n*1e-4, mass_L=.21, mass_H=.79, E=a, theta=dict(L=[1.], H=None), dsurf=g, work=w, bad_w=0., q_mid=q[0], q_end=q[1], st_E=b, E_step=dict(before=b, after=a, visc=v), secs=1.)); b = a + s.get(n, 0.)
    return dict(heads=[made_head(name)], rows=rows, lines=[] if name == "n60_run" else [lim], cq=None if name == "n60_run" else CQ, done=[True], stopped=0, trial=False, broken=0)
def write(place, name, rec, end=True, env=None):
    p = os.path.join(place, name); os.makedirs(p); c = RUNS[name]
    with open(os.path.join(p, "log"), "w", encoding="utf-8") as f:
        w = lambda x: print(json.dumps(x), file=f)
        [w(dict(head=h)) for h in rec["heads"]]; w(dict(rec=rec["rows"][0])); [w(dict(lines=l, CQ=rec["cq"])) for l in rec["lines"]]; [w(dict(rec=r)) for r in rec["rows"][1:]]
        if rec["stopped"]: w(dict(stopped=3, bad_w=1.))
        if end: [w(dict(done=x, secs=1., **(dict(trial=2) if rec["trial"] else {}))) for x in rec["done"]]
    if c["group"] == 2 and env is not False:
        v = {k: "unset" for k in ENV_UNSET}; N = c["N"]; v.update(NGQ="12", NGCT="24", CASE="tgs", WT="mass", PAD="1", XCROSS="1", R2DROPN="1", FINALPROJ="ne", R2ETA="0", RV="1", RHO="1e2" if c["r"] == 100 else "1e3", SHIFT="0", N=str(N), NC=str(2*N//3), M=str(c["M"]), NTH=str(64*(2*N//3)), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"); d = dict(script="145_energy_run.py", values=v, case=dict(RHO=v["RHO"]))
        if env: env(d)
        with open(os.path.join(place, f"{name}.145_energy_run.env.json"), "w") as f: json.dump(d, f)
def exact(rows):
    """the quantities of section 3 once more, written apart from measure(), in 40 digits."""
    getcontext().prec = 40; M = len(rows) - 1; z = Q(0); get_ = lambda n, *p: Q(get(rows[n], p)); d, tol, seam, say = [], [], [], []
    for n in range(1, M + 1):
        be, af, vi = (get_(n, "E_step", k) for k in ("before", "after", "visc")); wo, ds = get_(n, "work"), get_(n, "dsurf"); left = be - vi - ds + wo
        d.append(left - af); tol.append((8*get_(n, "st_E")).sqrt()*get_(n, "q_mid") + (2*max(left, z)).sqrt()*get_(n, "q_end") + Q(10)**-13*(be + af + vi + abs(wo) + abs(ds)))
        if n < M: nx = get_(n + 1, "E_step", "before"); seam.append(nx - af); say.append(nx + ds - be - wo - tol[-1])
    V = sum(get_(n, "E_step", "visc") for n in range(1, M + 1)); K = sum(tol, z)
    return dict(d=d, tol=tol, s=seam, V=V, K=K, W=sum((abs(get_(n, "work")) for n in range(1, M + 1)), z), up=sum((x for x in seam if x > 0), z), lost=sum(d, z), over_step=[i + 1 for i, x in enumerate(d) if x + tol[i] < 0], over_word=[i + 1 for i, x in enumerate(say) if x > 0])
def tools(quiet=False):
    bad, count = [], [0]
    def ok(what, holds):
        count[0] += 1; holds = bool(holds); bad.extend([] if holds else [what])
        if not quiet: print(("  成る " if holds else "  外れ ") + what)
    def row(what, want, name, change=None, fell=None, **kw):
        r = made(name, **kw); change and change(r); a = judge(name, r, fell); ok(f"{what}（{name}）→ 行 {want}", a["row"] == want); return a
    # (a) the quantities: a record of three steps worked out by hand, and random records in 40 digits
    H = [dict(k=0, E=12., mass_L=.5, mass_H=.5)] + [dict(k=n, E=e, mass_L=mL, mass_H=.5, work=w, dsurf=g, q_mid=qm, q_end=qe, st_E=se, E_step=dict(before=b, after=a, visc=v)) for n, e, mL, w, g, qm, qe, se, b, a, v in ((1, 9., .5, 1., .5, 3., 2., 8., 10., 8., 2.5), (2, 7., .505, -2., -1., .5, .25, 2., 9., 6., 0.), (3, 5., .5, 0., 0., 0., 1., 0., 5.5, 4., 1.))]
    m = measure(H); near = lambda x, y, t=1e-11: abs(x - y) <= t*max(1., abs(y)); ok("手で解いた 3 歩：d = 0, 2, .5", all(map(near, m["d"], (0., 2., .5)))); ok("手で解いた 3 歩：継ぎ目 = 1, −.5", all(map(near, m["s"], (1., -.5))))
    ok("手で解いた 3 歩：許し = 24+8, 2+1, 3", all(map(near, m["tol"], (32., 3., 3.)))); ok("手で解いた 3 歩：V = 3.5、W = 3、K = 38、Σd = 2.5、Σmax(s,0) = 1", all(map(near, (m["V"], m["W"], m["K"], m["lost"], m["up"]), (3.5, 3., 38., 2.5, 1.))))
    ok("手で解いた 3 歩：E(n) − before(n+1) の最大 = 2、T での E − after = 1、質量のずれ = .01 と 0", all(map(near, (m["E_gap"], m["E_end"], m["mL"], m["mH"]), (2., 1., .01, 0.))))
    import random; R = random.Random(145); far = 0.; same = True
    for t in range(40):
        u = lambda a: {n: a*R.uniform(-1, 1) for n in range(1, 25)}; r = made("f100_24" if t % 2 else "n24", d=u(1e-3), s=u(1e-3), visc={n: 1e-3*R.random() for n in range(1, 25)}, work=None if t % 2 else u(3e-3), dsurf=u(2e-3), q=(1e-4*R.random(), 1e-4*R.random())); m, e = measure(r["rows"]), exact(r["rows"]); far = max(far, *(abs(float(Q(x) - y)) for k in ("d", "tol", "s") for x, y in zip(m[k], e[k])), *(abs(float(Q(m[k]) - e[k])) for k in ("V", "K", "W", "up", "lost"))); same &= m["over_step"] == e["over_step"] and m["over_word"] == e["over_word"] and m["over_seam"] == (e["up"] > e["V"]/1000 + e["K"]) and m["over_loss"] == (e["lost"] > e["V"]/100 + e["K"]) and bool(m["over_step"])
    ok("乱数の 40 本：量が 40 桁の別の式と 1e-15 まで同じ", far < 1e-15); ok("乱数の 40 本：線を外れる歩の番号と、線の当否が同じ", same)
    # (b) every row of the table, on both sides of every line
    for n in ("n24", "n60_run", "r1_24", "r1000_24", "s36m", "h24_6", "h36_9", "f100_24", "f1000_36"): row("素直に失う", 8, n)
    T1 = 2*1e-13*math.sqrt(.5) + 1e-13*math.sqrt(.5) + 1e-13*(.25 + .2489 + 1e-3 + 1e-4)      # tol(1) of a record without outer force, to four digits
    for f, w in ((.9, 8), (1.1, 2)): row(f"歩 1 の d = −{f} 倍の許し", w, "f100_24", d={1: -f*T1}); row("最後の歩だけ" + (" d = −1e-6" if w == 2 else " d = 0"), w, "n24", d={24: -1e-6 if w == 2 else 0.})
    for f, w in ((.99, 8), (1.01, 3)):
        row(f"継ぎ目の足しの和が線の {f} 倍", w, "n24", s={n: f*.024/1000/23 for n in range(1, 24)}); row(f"継ぎ目の足しの和が線の {f} 倍", w, "f100_24", s={5: f*.024/1000/2, 9: f*.024/1000/2})
    row("足しと引きが打ち消しても、足しの和で見る", 3, "n24", s={3: 1e-3, 4: -1e-3}); row("継ぎ目の引きだけ", 8, "f100_24", s={3: -1e-2})
    small = dict(visc={5: 1e-9}, dsurf={5: 0.}, d={5: 0.})
    a = row("散逸のほとんど無い歩で、継ぎ目の線の内の足し", 4, "f100_24", s={5: 1e-5}, **small); ok("  外れた歩は 5 だけ", a["q"]["over_word"] == [5]); row("同じ足し、散逸の在る歩", 8, "f100_24", s={5: 1e-5}); row("同じ足しは、①では言葉どおりの線を当てない", 8, "n24", s={5: 1e-5}, **small)
    row("最後の歩には言葉どおりの線が無い（n = M−1 まで）", 8, "f100_24", visc={24: 1e-9}, dsurf={24: 0.}, d={24: 0.})
    row("言葉どおり：表面が縮んだ分の運動エネルギーの増えは増えでない", 8, "f100_24", dsurf={n: -5e-3 for n in range(1, 25)})
    for f, w in ((.99, 8), (1.01, 5)): row(f"失う分の和が線の {f} 倍", w, "n24", d={n: f*.024/100/24 for n in range(1, 25)})
    row("失いすぎの線は②に当てない", 8, "f100_24", d={n: 1e-3 for n in range(1, 25)})
    qq = lambda g, V: g*V/1e4/24/(3*math.sqrt(.5))      # q_mid = q_end = q: tol = 3 q sqrt(2 E), E about .25
    for f, w in ((.9, 8), (1.2, 6)): row(f"V と 1 万 K の比、q が {f} 倍", w, "f100_24", q=(qq(f, .024),)*2, dsurf={n: 0. for n in range(1, 25)}, start=.25, visc={n: 1e-3 for n in range(1, 25)})
    row("荷重が働いていない", 7, "n24", work={n: 0. for n in range(1, 25)}); row("仕事の和でなく絶対値の和で見る", 8, "n24", work={n: 2e-3*(-1)**n for n in range(1, 25)}); row("②の work = 0 は行 7 でない", 8, "f1000_24")
    row("順：2 と 3 と 5", 2, "n24", d={1: -1e-3, 2: 1e-2}, s={3: 1e-2}); row("順：3 と 4", 3, "f100_24", s={3: 1e-2}); row("順：3 と 5", 3, "n24", d={2: 1e-2}, s={3: 1e-2}); row("順：5 と 6", 5, "n24", d={n: 1e-2*.024 for n in range(1, 25)}, q=(qq(1.2, .024),)*2)
    row("順：6 と 7", 6, "n24", visc={n: 1e-12 for n in range(1, 25)}, work={n: 0. for n in range(1, 25)}, d={n: 0. for n in range(1, 25)}, s={n: 0. for n in range(1, 25)}); q9 = measure(made("n24")["rows"]); ok("確かめた歩が足りない → 行 9", row_of(1, dict(q9, seen=(23, 23)), 24) == 9 and row_of(1, dict(q9, seen=(24, 22)), 24) == 9 and row_of(1, q9, 24) == 8)
    # (c) row 1: gaps, NaN, unfinished, wrong records
    for n in ("n24", "f100_24"):
        for p in STEP + STATE + (("E_step",), ("stop", "solve")) + ((("e_L",),) if n == "n24" else ()): row("鍵を消す " + ".".join(p), 1, n, lambda r: get(r["rows"][9], p[:-1]).pop(p[-1]))
        for v in (math.nan, math.inf, -math.inf): row(f"st_E が {v}", 1, n, lambda r: r["rows"][9].update(st_E=v)); row(f"表に無い欄の {v}", 1, n, lambda r: r["rows"][4]["theta"].update(L=[v]))
        for p in STEP[:-1]: row("NaN " + ".".join(p), 1, n, lambda r: get(r["rows"][24], p[:-1]).update({p[-1]: math.nan}))
        row("歩の抜け", 1, n, lambda r: r["rows"].pop(7)); row("最後の歩が無い", 1, n, lambda r: r["rows"].pop()); row("始めの行が無い", 1, n, lambda r: r["rows"].pop(0)); row("歩の重なり", 1, n, lambda r: r["rows"].insert(8, copy.deepcopy(r["rows"][7]))); row("歩の番号の付け違い", 1, n, lambda r: r["rows"][7].update(k=8)); row("歩の順の入れ替え", 1, n, lambda r: r["rows"].insert(3, r["rows"].pop(4)))
        row("落ちた点", 1, n, lambda r: r["rows"][24].update(bad_w=1e-17)); row("読めない行", 1, n, lambda r: r.update(broken=1)); row("止まった", 1, n, lambda r: r.update(stopped=1, done=[False])); row("終わりの行が無い", 1, n, lambda r: r.update(done=[])); row("落ちたと名指した", 1, n, fell="例"); row("数でない欄", 1, n, lambda r: r["rows"][3].update(work="0")); row("停止の線に届いていない", 1, n, lambda r: r["rows"][3]["stop"].update(theta=1e-8))
    row("②で work が 1 歩だけ 0 でない", 1, "f100_24", work={24: 1e-300}); row("②で work = −0.0 は 0", 8, "f100_24", lambda r: r["rows"][3].update(work=-0.0)); ok("行 1 は、線を外れる記録でも先", judge("n24", dict(made("n24", d={3: -1.}), done=[False]))["row"] == 1)
    # (c2) a negative st_E, q_mid or q_end is not in the words of row 1; its step cannot be confirmed: not row 8, so row 9, unless a line is broken at another step
    for n in ("n24", "f100_24"):
        for key in ("st_E", "q_mid", "q_end"):
            for k in (1, 7, 24): a = row(f"歩 {k} の {key} が負", 9, n, lambda r: r["rows"][k].update({key: -1e-13})); ok(f"  その歩 {k} を名指す", a["q"]["blind"] == [k] and f"[{k}]" in a["why"][0])
        r = made(n); r["rows"][7].update(st_E=-1.); recs = {m: made(m) for m in names(RUNS[n]["group"])}; recs[n] = r; x = report(RUNS[n]["group"], recs); ok(f"負の欄の在る記録を組で読む → その走りだけ行 9、組は「い」（{n}）", {m for m, w in x[1].items() if w != 8} == {n} and x[1][n] == 9 and x[2] == "い" and "表の穴" in x[0])
        row("負の歩と、別の歩で歩の中の線を外れる", 2, n, lambda r: r["rows"][3].update(q_mid=-1.), d={9: -1e-3}); row("負の歩と、落ちた点", 1, n, lambda r: (r["rows"][3].update(q_mid=-1.), r["rows"][5].update(bad_w=1.))); row("許しの式の欄が 0 や −0.0 は負でない", 8, n, lambda r: r["rows"][3].update(q_mid=0., q_end=-0.0))
    row("負の歩と、別の歩で言葉どおりの線を外れる", 4, "f100_24", lambda r: r["rows"][3].update(q_end=-1.), s={5: 1e-5}, **small)
    # (d) wrong columns: a record that is right with d = 0 or a small loss, with one column altered
    flip = lambda key, f: lambda r: [x["E_step"].update({key: f(x["E_step"][key])}) if key == "visc" else x.update({key: f(x[key])}) for x in r["rows"][1:]]
    row("work の符号違い", 2, "n24", flip("work", lambda x: -x)); row("dsurf の符号違い（足す向き）", 2, "f100_24", flip("dsurf", lambda x: -x), dsurf={n: -1e-3 for n in range(1, 25)}); row("dsurf の符号違い（失う向き）", 5, "n24", flip("dsurf", lambda x: -x)); row("visc が 2 倍", 2, "n24", flip("visc", lambda x: 2*x)); row("visc が半分", 5, "n24", flip("visc", lambda x: x/2))
    row("before と after の取り違え", 2, "f100_24", lambda r: [x["E_step"].update(before=x["E_step"]["after"], after=x["E_step"]["before"]) for x in r["rows"][1:]]); row("after の代わりに自分の点の和", 2, "n24", lambda r: [x["E_step"].update(after=x["E_step"]["after"]*1.01) for x in r["rows"][1:]])
    # (e) the controls of section 5, and readers that answer wrongly
    for n in RUNS: r = made(n); a = judge(n, r); ok(f"対照が 3 つとも成る（{n}、k = {min(7, RUNS[n]['M']//2)}）", a["row"] == 8 and not controls(n, r, a))
    r = made("n24", s={3: 1e-2}); ok("元が行 3 でも対照は成る", not controls("n24", r, judge("n24", r))); r = made("n24", d={3: -1e-2}); ok("元が行 2 なら work の対照だけ", not controls("n24", r, judge("n24", r))); before = json.dumps(made("n24")); r = made("n24"); controls("n24", r, judge("n24", r)); ok("対照は元の記録を替えない", json.dumps(r) == before)
    seen = []; r = made("n48"); a = judge("n48", r); controls("n48", r, a, lambda n, x: seen.append([i for i, (y, z) in enumerate(zip(x["rows"], r["rows"])) if y != z]) or judge(n, x)); r = made("h24_6"); a = judge("h24_6", r); controls("h24_6", r, a, lambda n, x: seen.append([i for i, (y, z) in enumerate(zip(x["rows"], r["rows"])) if y != z]) or judge(n, x)); ok("対照が替える歩：M = 96 で 7・8・7、M = 6 で 3・4・3", seen == [[7], [8], [7], [3], [4], [3]])
    r = made("f100_24", q=(qq(1e4, .024),)*2); a = judge("f100_24", r); ok("許しが散逸と同じ大きさ（行 6）でも対照は成る", a["row"] == 6 and a["q"]["K"] > .5*a["q"]["V"] and not controls("f100_24", r, a))
    def liar(row_, to):
        def f(name, rec, fell=None): a = dict(judge(name, rec, fell)); a["row"] = to if a["row"] == row_ else a["row"]; a["q"] = a["q"] or measure(made(name)["rows"]); return a
        return f
    for row_ in (1, 2, 3): x = report(2, {n: made(n) for n in names(2)}, judge=liar(row_, 8)); ok(f"行 {row_} を見落とす読み → 全部が行 0、組は「い」", set(x[1].values()) == {0} and x[2] == "い")
    # (f) the words of the sets
    A, B = ({n: 8 for n in names(g, True)} for g in (1, 2)); ok("組①の本体は 16 本、記録だけ 10 本、組②は 4 本", (len(A), len(names(1, False)), len(B), len(names(2))) == (16, 10, 4, 4)); ok("組①の全部が 8 → う", group_word(1, A) == ("う", "この組では、仕事と散逸で説明できない増えは無い")); ok("組②の全部が 8 → う", group_word(2, B) == ("う", "この組では増えない"))
    for v, t in WORD.items():
        k, x = group_word(1, {**A, "r1_36": v}); ok(f"1 本だけ行 {v} → " + ("あ" if 2 <= v <= 5 else "い"), k == ("あ" if 2 <= v <= 5 else "い") and "r1_36" in x and t in x and "無い" not in x.replace(t, ""))
    k, x = group_word(2, {**B, "f100_24": 4, "f100_36": 3, "f1000_24": 1}); ok("語が混じる → 番号の一番小さい語、ほかも名指す", k == "あ" and x.startswith("継ぎ目で増える（f100_36") and "f100_24＝増える" in x and "f1000_24＝読めない" in x)
    for w, z in (("1 本足りない", {n: 8 for n in list(A)[1:]}), ("記録だけの走りを混ぜる", {**A, "t12": 8}), ("組②の走りを混ぜる", {**A, "f100_24": 8})):
        try: group_word(1, z); ok("組の語：" + w + " → 出さない", False)
        except ValueError: ok("組の語：" + w + " → 出さない", True)
    # (g) the door: what must not open, on files
    root = tempfile.mkdtemp(prefix="energy_read2_")
    try:
        serial = [0]
        def place(group, change=None, leave=(), ends=None, envs=None, **kw):
            serial[0] += 1; p = os.path.join(root, str(serial[0])); os.makedirs(p)
            for n in names(group):
                if n in leave: continue
                r = made(n, **kw); change and change(n, r); write(p, n, r, end=not (ends and n in ends), env=(envs or {}).get(n))
            return p
        def door(group, places, fell=()):
            got, no = find(group, places, fell); return got, no
        good = {g: place(g) for g in (1, 2)}
        for g in (1, 2): got, no = door(g, [good[g]]); x = report(g, {n: v[1] for n, v in got.items()}); ok(f"組{g} の素直な記録 → 全部が行 8、う", not no and set(x[1].values()) == {8} and x[2] == "う" and x[0].count("中が軽い滴") == len(names(g)) + 1)
        def shut(what, group, places, fell=(), who=None): no = door(group, places, fell)[1]; ok(what + " → 開かない", no if who is None else who in no)
        shut("組②の置き場を組①として", 1, [good[2]]); shut("組①の置き場を組②として", 2, [good[1]]); shut("1 本無い", 1, [place(1, leave=("k48_12",))], who="k48_12")
        swap = lambda a, b: lambda n, r: r.update({k: made(b if n == a else a)[k] for k in ("heads", "rows", "lines", "cq")}) if n in (a, b) else None
        for a, b in (("s36p", "s36m"), ("n24", "h24_12"), ("r1_24", "r1000_24"), ("t24", "k48_24"), ("n48", "t48"), ("n24", "r1000_24")): shut(f"{a} と {b} の取り違え", 1, [place(1, swap(a, b))], who=a)
        for a, b in (("f100_24", "f1000_24"), ("f100_24", "f100_36")): shut(f"{a} と {b} の取り違え", 2, [place(2, swap(a, b))], who=a)
        for k, v in dict(N=36, Nc=24, M=54, r=1., mmu=10., theta=.1, NTH=512, CASE="tg", WT="half", WL=.5, SGM=0., R=.25, center=[.6, .55], shift=.3, T=.1, tau=.1/24, force="none", driver=NO_LOAD).items(): shut(f"設定違い {k}", 1, [place(1, lambda n, r: r["heads"][0].update({k: v}) if n == "n24" else None)], who="n24")
        for k in ("ta.py", "stop.py", *SCHEME): shut(f"台本違い {k}", 1, [place(1, lambda n, r: r["heads"][0]["sha256"].update({k: "0"*64}) if n == "r1_24" else None)], who="r1_24")
        shut("停止の線の値違い", 1, [place(1, lambda n, r: r["lines"][0].update(solve=1e-6) if n == "n36" else None)], who="n36"); shut("停止の線の版でない n24", 1, [place(1, lambda n, r: (r["heads"][0]["sha256"].pop("stop.py"), r.update(lines=[], cq=None)) if n == "n24" else None)], who="n24"); shut("n60_run に停止の線の版", 1, [place(1, lambda n, r: r.update(lines=[stop_lines(RUNS[n])], cq=CQ) if n == "n60_run" else None)], who="n60_run")
        shut("停止の線の係数違い", 1, [place(1, lambda n, r: r.update(cq=.001) if n == "n36" else None)], who="n36"); shut("n60_run の頭に停止の線の台本", 1, [place(1, lambda n, r: r["heads"][0]["sha256"].update({"stop.py": STOP_PY}) if n == "n60_run" else None)], who="n60_run")
        shut("頭が 2 つ", 2, [place(2, lambda n, r: r["heads"].append(made_head(n)) if n == "f100_24" else None)], who="f100_24"); shut("外力を残した記録", 2, [place(2, lambda n, r: r["heads"][0].update(force="exact") if n == "f100_24" else None)], who="f100_24"); shut("外力の欄が無い記録", 2, [place(2, lambda n, r: r["heads"][0].pop("force") if n == "f100_24" else None)], who="f100_24"); shut("走りの口の版違い", 2, [place(2, lambda n, r: r["heads"][0].update(driver="0"*64) if n == "f100_24" else None)], who="f100_24"); shut("試しの記録", 2, [place(2, lambda n, r: r.update(trial=True, done=[False]) if n == "f100_24" else None)], who="f100_24")
        shut("環境の門の記録が無い", 2, [place(2, envs={"f1000_36": False})], who="f1000_36")
        for w, e in (("RHO 違い", lambda d: d["values"].update(RHO="1e2")), ("NGCT 違い", lambda d: d["values"].update(NGCT="32")), ("M 違い", lambda d: d["values"].update(M="24")), ("CQ が在る", lambda d: d["values"].update(CQ=".01")), ("欄が無い", lambda d: d["values"].pop("FQ")), ("名指しに CQ", lambda d: d["case"].update(CQ=".001")), ("別の台本", lambda d: d.update(script="ts.py")), ("SHIFT", lambda d: d["values"].update(SHIFT=".3")), ("壊れた形", lambda d: d.pop("values"))): shut("環境の門：" + w, 2, [place(2, envs={"f1000_36": e})], who="f1000_36")
        shut("同じ設定の記録が 2 つの置き場に在る", 2, [good[2], place(2)]); half = place(2, ends=("f1000_24",)); shut("途中（終わりの行が無い）", 2, [half], who="f1000_24"); got, no = door(2, [half], {"f1000_24": "例"}); ok("落ちたと名指した → 開き、その走りは行 1、組は「い」", not no and report(2, {n: v[1] for n, v in got.items()}, {"f1000_24": "例"})[1:] == ({"f100_24": 8, "f100_36": 8, "f1000_24": 1, "f1000_36": 8}, "い")); shut("終わった走りを落ちたと名指す", 2, [good[2]], {"f100_24": "例"}, who="f100_24")
        st = place(2, lambda n, r: r.update(stopped=1, done=[False]) if n == "f100_24" else None); got, no = door(2, [st]); ok("方式の側で止まった記録（stopped）→ 開き、行 1", not no and report(2, {n: v[1] for n, v in got.items()})[1]["f100_24"] == 1)
        old = os.path.join(root, "old"); os.makedirs(old); r = made("n24"); r["heads"][0]["sha256"].pop("stop.py"); r.update(lines=[], cq=None); write(old, "n24", r); r = made("n60_run"); write(old, "n60_run", r); new = place(1, leave=("n60_run",)); ok("前の版の n24 が別の置き場に在っても、順によらず正しい方を取る", all(not (g := door(1, ps))[1] and g[0]["n24"][0] == ps.index(new) + 1 and g[0]["n60_run"][0] == ps.index(old) + 1 for ps in ([old, new], [new, old])))
        bad_line = place(2)
        with open(os.path.join(bad_line, "f100_24", "log"), "a") as f: f.write('{"rec": {"k": 24, "E"')
        ok("切れた行 → 行 1", judge("f100_24", door(2, [bad_line])[0]["f100_24"][1])["row"] == 1)
        def refused(*a):
            try: opened(*a); return False
            except Refused: return True
        real, tab, alt = TABLE, os.path.join(root, "table"), os.path.join(root, "altered")
        with open(tab, "wb") as f: f.write(b"example")
        with open(alt, "wb") as f: f.write(b"example ")
        sha = hashlib.sha256(b"example").hexdigest(); ok("この台本の表でない表（例の字）→ 開かない", refused(sha, tab, 2, [good[2]], {}))
        try:
            globals()["TABLE"] = sha; ok("表・組・設定・本数・終わりが全部合う → 開く", opened(sha, tab, 2, [good[2]], {})[2] == "う" and opened(sha, tab, 1, [good[1]], {})[2] == "う")
            for w, a in (("渡した SHA-256 が違う", ("0"*64, tab, 2, [good[2]], {})), ("表のファイルの中身が違う", (sha, alt, 2, [good[2]], {})), ("表のファイルが無い", (sha, os.path.join(root, "none"), 2, [good[2]], {})), ("組が違う", (sha, tab, 1, [good[2]], {})), ("途中", (sha, tab, 2, [half], {})), ("--fell の名がほかの組", (sha, tab, 2, [good[2]], {"n24": "例"}))): ok(w + " → 開かない", refused(*a))
        finally: globals()["TABLE"] = real
        # the closed look prints nothing measured: every measured column of these records holds the digits 7391
        def mark(n, r):
            for x in r["rows"]:
                for k in ("E", "e_L", "dsurf", "st_E", "q_mid"): x.update({k: 7.391e-5} if k in x else {})
                if "E_step" in x: x["E_step"] = {k: 7.391e-3 for k in x["E_step"]}
        for g in (1, 2):
            f = io.StringIO()
            with contextlib.redirect_stdout(f): full = closed((g,), [place(g, mark)])
            t = f.getvalue().split("\n", 1)[1]; ok(f"値を出さない口（組{g}）：値も表の語も出ない、そろっていると言う", full and "7391" not in t.replace(".", "") and not any(w in t for w in [*WORD.values(), word(g, 8)]))
        f = io.StringIO()
        with contextlib.redirect_stdout(f): full = closed((2,), [place(2, lambda n, r: r["rows"][5].update(q_end=math.nan) if n == "f100_36" else None)])
        ok("値を出さない口：NaN を欄の名と歩で言う", not full and "q_end（1 行、始めは歩 5）" in f.getvalue())
    finally: shutil.rmtree(root)
    print(f"道具の行 {count[0] - len(bad)}／{count[0]}" + ("" if not bad else "\n外れ：\n  " + "\n  ".join(bad))); return not bad
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
