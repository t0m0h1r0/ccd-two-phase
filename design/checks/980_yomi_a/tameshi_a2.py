"""yomi_a2.py を、作った入力と偽の門で確かめる。tameshi_a2.py <一時の場所（無いこと）> <kotei980.json> <表 980_LINES.md> [--nokosu]
一時の場所に木を作り、台本 2 本の写しと偽の tools/ops/open_gate.py を置く。偽の門が使われる事を先に確かめ、外れたら何も試さない。
実の走りは読まない。偽の置き場は段 2 の 16 本（720 歩）と段 1 の S0・S2 の 8 本（320 歩）。同じ中身の状態は hard link で置く（量を増やさない）。
門と出力の試しは台本を別の過程で流す。線と語の試しは、写しの load・judge を同じ過程で呼び、1 本だけ替える。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import copy, hashlib, importlib.util, json, math, shutil, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FAKE = '''"""偽の門（試し専用）。git を呼ばない。allow.txt に在る組だけを許す"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
def require_open(table_version, group, repo=None):
    with open(os.path.join(HERE, "calls.txt"), "a") as f: f.write("FAKE %s %s\\n" % (table_version, group))
    with open(os.path.join(HERE, "allow.txt")) as f: ok = f.read().split()
    if group not in ok: raise SystemExit("FAKE-GATE: not permitted " + group)
    return "0" * 40
'''
GAMMA, R = 0.1, 0.26
LEN = 2 * math.pi * R + 0.01          # gamma (L - 2 sqrt(pi A)) = .001。E0 = .002 で V = .003
E0, V = 0.002, 0.003
ICHI = {"1": (0, 0), "2": (0.31, 0.17), "3": (0.5, 0.23)}


def load_mod(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def sha(f):
    with open(f, "rb") as h: return hashlib.sha256(h.read()).hexdigest()


def put(f, i, v): f[i] = v


class Make:
    def __init__(s, Y, kotei, table):
        s.Y, s.F0, s.kotei, s.hyou = Y, [float(v) for v in Y.A1.basis()[0]], sha(kotei), sha(table); s.start, s.bn = {}, {}

    def coef(s, z):
        n = len(z); A = np.zeros((n, n))
        for j in range(n):
            for a in range(6): A[j, (j + a - 2) % n] += s.F0[a]
        return np.linalg.solve(A, z.real) + 1j * np.linalg.solve(A, z.imag)

    def shape(s, name):
        """始めの曲線の係数（表の 1.1・2.1 節の字から、ここで別に作る）"""
        kind, _, N, pos = name.split("_"); N = int(N); n = 2 * N // 3; ctr = complex(0.5 + ICHI[pos][0] / N, 0.5 + ICHI[pos][1] / N); t = 2 * np.pi * np.arange(n) / n
        if kind == "S0": return s.coef(ctr + R * np.exp(1j * t)), ctr
        if kind[0] == "S": return s.coef(ctr + R * np.exp(1j * (t + 0.02 * np.sin(2 * t + 0.7)))), ctr
        q = 1 / math.sqrt(1 + (0.05 ** 2 + 0.03 ** 2) / 2); r = lambda a: R * q * (1 + 0.05 * np.cos(2 * (a - 0.3)) + 0.03 * np.cos(3 * (a - 1.1)))
        m = 4096; g = 2 * np.pi * np.arange(m) / m; z = r(g) * np.exp(1j * g); k = np.fft.fftfreq(m, 1 / m); sp = np.abs(np.fft.ifft(1j * k * np.fft.fft(z))); F = np.fft.fft(sp); j = np.arange(1, 200)
        L = lambda a: F[0].real / m * a + 2 * ((np.exp(1j * np.outer(a, j)) - 1) * (F[j] / m / (1j * j))).sum(1).real; sq = lambda a: F[0].real / m + 2 * (np.exp(1j * np.outer(a, j)) * F[j] / m).sum(1).real
        a = t.copy(); full = F[0].real / m * 2 * np.pi
        for _ in range(12): a = a - (L(a) - full * np.arange(n) / n) / sq(a)
        return s.coef(ctr + r(a) * np.exp(1j * a)), ctr

    def base(s, name):
        kind, drop, N, _ = name.split("_"); N = int(N); M = N * N * 10 // 18
        if name not in s.start: s.start[name] = s.shape(name)
        if kind in ("S2", "S3") and name not in s.bn: s.bn[name] = s.Y.A1.bn_value(s.start[name][0], GAMMA)
        sp = dict(M=M, N=N, n_pts=1000, seam=[0.0] * M, d=[0.0] * M, L0=[LEN] * M, L1=[LEN] * M, curves={}, mids={}, cells_from=None, dual=1e-16, head={}, rows=None, bn=1.0, more=None)
        if kind[0] == "M": return dict(sp, E=E0, phi=[0.001 / M] * M, u=[0.01] * (M + 1), spd=[0.02] * (M + 1))
        u36 = 0.5 * s.bn.get(name.replace("_24_", "_36_"), 0.0) if kind == "S2" else 0.0
        if kind == "S2" and not u36: raise SystemExit("格子 36 を先に作る")
        u = 1e-13 if kind == "S0" else 0.5 * s.bn[name] if N == 36 else u36 * 1.5 ** 4          # 24→36 の傾き 4
        return dict(sp, E=0.0, phi=[1e-24] * M, u=[u] * (M + 1), spd=[1e-5] * (M + 1))

    def write(s, root, name, sp):
        d = f"{root}/{name}"; shutil.rmtree(d, ignore_errors=True); os.makedirs(d); kind, drop, _, pos = name.split("_"); M, N = sp["M"], sp["N"]; c0, ctr = s.start[name]; far = kind in ("MC", "S3"); done = {}

        def npz(f, c, cells, key):
            """同じ中身なら、前に書いた物への hard link"""
            k = (key, c.tobytes(), tuple(cells))
            if k in done: os.link(done[k], f); return
            np.savez(f, **{key: c, "y1" if key == "c1" else "ym": np.zeros(1), **({"cells": np.array(cells)} if key == "c1" else {})}); done[k] = f

        areas, seen = [], {}
        for k in range(M + 1):
            c = sp["curves"].get(k, c0); cells = (1, 0) if sp["cells_from"] is not None and k >= sp["cells_from"] else (0, 0); c1 = c - complex(*cells) / N
            if c1.tobytes() not in seen: seen[c1.tobytes()] = s.Y.A1.Curve(c1).A
            areas.append(seen[c1.tobytes()]); npz(f"{d}/s_{k:03d}.npz", c1, cells, "c1")
            if k: npz(f"{d}/st_{k:03d}.npz", sp["mids"].get(k, c) - complex(*cells) / N, cells, "cm")
        light, inn = 0.001, drop == "l"; mk = 1e-4 if far else 0.01
        head = dict(name=name, kind=kind, drop=drop, pos=pos, kazu=None, hyou=s.hyou, ten=256 if far else 64, NTH=(256 if far else 64) * (2 * N // 3), kn=True, U=[0.0, 0.0], N=N, Nc=2 * N // 3, M=M, rL=light if inn else 1.0, rH=1.0 if inn else light, muL=mk if inn else 0.01, muH=0.01 if inn else mk,
                    SGM=GAMMA, R=R, center=[ctr.real, ctr.imag], T=1.0, tau=1.0 / M, force=False, load=False, CQ=0.01, DEEP=0, start_sha256=hashlib.sha256(c0.tobytes()).hexdigest(), sha256={"kotei980.json": s.kotei}); head.update(sp["head"])
        rows = [dict(head=head), dict(lines=dict(curve=1.0), CQ=0.01)]; E = sp["E"]
        rec = lambda k: dict(k=k, u_rho=sp["u"][k], umax_L=sp["spd"][k] / 2, umax_H=sp["spd"][k], area=areas[k], E=E, e_L=float("nan")); rows.append(dict(rec=rec(0)))
        for n in range(M):
            ds = GAMMA * (sp["L1"][n] - sp["L0"][n]); after = E + sp["d"][n] - sp["phi"][n] - ds; b = E; E = after + sp["seam"][n]; r = rec(n + 1)
            r.update(cells=[1, 0] if sp["cells_from"] is not None and n + 1 >= sp["cells_from"] else [0, 0], E_step=dict(before=b, after=after, visc=sp["phi"][n]), work=0.0, dsurf=ds, stop=dict(curve=1e-18, solve=1e-18, theta=1e-18, map=1e-18, theta_it=[[1.0]]),
                     kn=dict(L0=sp["L0"][n], L1=sp["L1"][n], work_s=0.0, work_e=0.0, drop=0.0, mu=0.0, dA=0.0, dual_s=sp["dual"], dual_e=sp["dual"], n_pts=sp["n_pts"], n_curve=50 * 2 * N // 3, sg=GAMMA)); rows.append(dict(rec=r))
        rows.append(dict(done=True, secs=1.0, E_next=[E, 0.0]))
        if sp["rows"]: rows = sp["rows"](rows)
        with open(d + "/log", "w") as f: f.writelines((q if isinstance(q, str) else json.dumps(q)) + "\n" for q in rows)
        with open(d + "/gate.jsonl", "w") as f: f.writelines('{"k": %d}\n' % k for k in [1, *range(10, M + 1, 10)])
        with open(d + "/deguchi.json", "w") as f: json.dump(dict(name=name, steps=M, log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl")), f)
        if kind[0] == "S":
            with open(d + "/bn.json", "w") as f: json.dump(dict(name=name, B_N=repr(s.bn.get(name, 0.0) * sp["bn"])), f)
        if sp["more"]: sp["more"](d)


def main(tmp, kotei, table, keep, bun):
    """bun：""（全部）・"mae"（決め 1〜15 までの場合）・"ato"（決め 20〜25 の場合）。台帳の 1 回の予約に収めるため。門・全部が内などの場合でない確かめは、どれでも流す"""
    bu, ban = [0], [0]          # bu：今の場合が前の組か後の組か。ban：場合の数
    os.makedirs(tmp)          # 在れば止まる
    tool, ops, dan1, dan2 = tmp + "/tree/design/checks/980_yomi_a", tmp + "/tree/tools/ops", tmp + "/dan1", tmp + "/dan2"
    os.makedirs(tool); os.makedirs(ops); os.makedirs(dan1); os.makedirs(dan2)
    for f in ("yomi_a.py", "yomi_a2.py"): shutil.copy(f"{HERE}/{f}", f"{tool}/{f}")
    with open(ops + "/open_gate.py", "w") as f: f.write(FAKE)
    results = []

    def allow(*g):
        with open(ops + "/allow.txt", "w") as f: f.write(" ".join(g))

    def run(d1=dan1, d2=dan2, tab=table, ko=kotei):
        o = tmp + "/out.json"
        for f in (o, o + ".ho.json"):
            if os.path.exists(f): os.remove(f)
        p = subprocess.run([sys.executable, "-I", tool + "/yomi_a2.py", d1, d2, ko, tab, o], capture_output=True, text=True)
        if not os.path.exists(o): return p, None
        with open(o) as f: return p, json.load(f)

    def check(label, cond, info=""):
        results.append(bool(cond)); print(("OK " if cond else "NG ") + label + ("" if cond else " : " + str(info)[:900]), flush=True)

    # --- 門（置き場が無いまま） ---
    allow(); p, q = run(tmp + "/nai", tmp + "/nai")
    calls = open(ops + "/calls.txt").read() if os.path.exists(ops + "/calls.txt") else ""
    check("偽の門が使われ、全部断ると出力が無い", p.returncode == 1 and q is None and "FAKE-GATE" in p.stderr and "f3e581bf41e6be8f880993bbf08a49eeed3b9954 980-S-dan2" in calls and "f3e581bf41e6be8f880993bbf08a49eeed3b9954 980-M4abc-dan2" in calls, p.stderr)
    if not results[-1]: raise SystemExit("偽の門が使われていない：止める")
    allow("980-S-dan2"); p, q = run(tmp + "/nai", tmp + "/nai"); check("S の段 2 だけの許し（段 1 の S が無い）：開かない", p.returncode == 1 and q is None, p.stderr)
    allow("980-M4abc-dan2"); p, q = run(tmp + "/nai", tmp + "/nai")
    check("M4 だけの許し：S は出ない。記録が無い 8 本は NOT RUN・判定不能", q and set(q["sheets"]) == {"M4"} and len(q["runs"]) == 8 and all(x["status"] == "NOT RUN" and (x["row"], x["word"]) == (1, "判定不能") for x in q["runs"].values()) and q["sheets"]["M4"]["word"] == "判定不能", p.stderr or q)
    allow("980-S-dan2", "980-S-dan1"); p, q = run(tmp + "/nai", tmp + "/nai"); check("S だけの許し：M4 は出ない", q and set(q["sheets"]) == {"S"} and len(q["runs"]) == 8 and q["sheets"]["S"]["word"] == "判定不能", p.stderr or q)
    allow("980-S-dan2", "980-S-dan1", "980-M4abc-dan2")
    with open(tmp + "/hyou_chigai", "w") as f: f.write("x")
    p, q = run(tab=tmp + "/hyou_chigai"); check("別の表を渡すと止まる", p.returncode == 1 and q is None and "固定の表" in p.stderr, p.stderr)
    with open(kotei) as f: j = json.load(f)
    j["M"]["l"]["gamma"]["v"] = 0.2
    with open(tmp + "/kotei_chigai", "w") as f: json.dump(j, f)
    p, q = run(ko=tmp + "/kotei_chigai"); check("数の紙が表と違うと止まる", p.returncode == 1 and q is None and "数の紙" in p.stderr, p.stderr)

    # --- 全部が内 ---
    Y = load_mod(tool + "/yomi_a2.py", "yomi2_copy"); mk = Make(Y, kotei, table); names = Y.NAMES["M4"] + Y.NAMES["S"] + Y.DAN1; base = {}
    for n in names: base[n] = mk.base(n); mk.write(dan1 if "_24_" in n else dan2, n, base[n])
    p, q = run(); r = q["runs"] if q else {}
    m = [r.get(n, {}) for n in Y.NAMES["M4"]]; check("全部が内：M4 の 8 本は行 6 条件付き、組の語はまだ", q and all(x["row"] == 6 and x["word"] == "条件付き" and all(x["lines"][k]["pass"] is True for k in ("1", "1a", "2", "3", "4")) for x in m) and q["sheets"]["M4"]["word"] is None, p.stderr or m)
    if not results[-1]: print(json.dumps(r, ensure_ascii=False)[:3000])
    ss = [r.get(n, {}) for n in Y.NAMES["S"]]; check("全部が内：S の 8 本は語が出ず、線 6 の pass は null、線 7・8 は内", q and all(x["complete"] and x["word"] is None and x["row"] is None and x["lines"]["6"]["pass"] is None and x["lines"]["7"]["pass"] and x["lines"]["8"]["pass"] and x["note"].startswith("語はまだ出ない") for x in ss) and q["sheets"]["S"]["word"] is None, ss)
    if not all(results): raise SystemExit("もとの入力が内でない：ここで止める")
    check("256 点の字が MC・S3 に付く", all(r[n]["note"].count("256 点") == (n[:2] in ("MC", "S3")) for n in r))
    w = r["S2_h_36_3"]["mado"]; g = lambda M, N: math.sqrt(1e-24 * M / 0.01) * 2e-18
    check("窓の手の数（F・傾き 4）", math.isclose(w["F"], 180 * (3e-16 + g(720, 36)) + 1e-12, rel_tol=1e-9) and math.isclose(w["katamuki_24_36"], 4, rel_tol=1e-9) and w["state"] == "1.8 以上", w)
    check("粘性比 100 の e_n は小さい方の粘性", math.isclose(r["S3_l_36_1"]["sum_e_n"], 720 * (3e-16 + math.sqrt(1e-24 * 720 / 1e-4) * 2e-18), rel_tol=1e-12), r["S3_l_36_1"]["sum_e_n"])
    with open(tmp + "/out.json.ho.json") as f: h = json.load(f)
    kk = (2 * E0 - 0.001 / 720 + 2 * GAMMA * LEN + 0.001 / 720) * (1000 + 2 * 1200) * 2.0 ** -53
    check("毎歩の並び：8 本、720 歩、K_1 の手の数、V の手の数", len(h) == 8 and all(len(v["K"]) == 720 and len(v["E_furui"]) == len(v["E_jibun"]) == 721 for v in h.values()) and math.isclose(h["MA_l_36_1"]["K"][0], kk, rel_tol=1e-9) and math.isclose(r["MA_l_36_1"]["V"], E0 + GAMMA * (LEN - 2 * math.sqrt(math.pi * Y.A1.Curve(mk.start["MA_l_36_1"][0]).A)), rel_tol=1e-9) and math.isclose(r["MA_l_36_1"]["V"], V, rel_tol=1e-3), (h["MA_l_36_1"]["K"][0], kk, r["MA_l_36_1"]["V"]))

    # --- 1 本だけ替える ---
    ksha = sha(kotei); opened, watch = [], [False]; os.makedirs(dan1 + "/S1_l_24_1")
    with open(dan1 + "/S1_l_24_1/log", "w") as f: f.write("{}\n")

    def hook(ev, args):
        """python が開くファイルの全部（open・np.load の両方）を控える"""
        if watch[0] and ev == "open" and isinstance(args[0], (str, os.PathLike)): opened.append(os.path.relpath(os.fspath(args[0]), tmp))
        if watch[0] and ev in ("os.listdir", "os.scandir"): opened.append("ichiran:" + str(args[0]))
    sys.addaudithook(hook); watch[0] = True; reads = {s: Y.load(s, dan1, dan2, ksha) for s in ("M4", "S")}; watch[0] = False
    want = {f"dan1/{n}/{f}" for n in Y.DAN1 for f in ("log", "deguchi.json")}; got = {f for f in opened if not f.startswith(("dan2/", "../"))}          # ../ は python の部品
    check("段 1 で開いたのは、名指した 8 本の log と deguchi.json の 16 個だけ（控えは段 2 の状態も拾う）", len(Y.DAN1) == 8 and got == want and "dan2/S2_l_36_1/st_720.npz" in opened, sorted(got ^ want))

    def case(label, name, edit, expect, target=None):
        """name を替えて読み直し、target（無ければ name）の出力と組の語を見て、戻す"""
        if bun == ("ato", "mae")[bu[0]]: return
        if bun == "kata" and not any(w in label for w in ("状態", "始め", "決め 6", "決め 10", "決め 12", "決め 14", "決め 38", "決め 40", "決め 41", "y1・ym")): return
        ban[0] += 1; sheet = "M4" if name[0] == "M" else "S"; old = "_24_" in name; root = dan1 if old else dan2; sp = copy.copy(base[name])
        for k in ("seam", "d", "L0", "L1", "phi", "u", "spd"): sp[k] = list(sp[k])
        for k in ("curves", "mids", "head"): sp[k] = dict(sp[k])
        edit(sp); mk.write(root, name, sp); r2 = dict(reads[sheet]); r2[name] = (Y.read_dan1 if old else Y.read_run)(f"{root}/{name}", name, ksha); x, sh, _ = Y.judge(sheet, r2) if name[0] == "S" and old else one(sheet, r2, target or name)
        x = x[target or name]; json.dumps(x, allow_nan=False)
        check(label, expect(x) and (sh["word"] == x["word"] if x["word"] in ("未達", "判定不能") else sh["word"] is None), (x, sh)); mk.write(root, name, base[name])

    cache = {}

    def one(sheet, r2, name):
        """ほかの 7 本の判じは替わらないので、前の物を使う"""
        if sheet not in cache: cache[sheet] = {n: Y.judge_run(n, reads[sheet])[0] for n in Y.NAMES[sheet]}
        x = dict(cache[sheet]); x[name] = Y.judge_run(name, r2)[0]; return x, Y.sheet_word(sheet, x), None

    out = lambda x: sorted(k for k, v in x["lines"].items() if v["pass"] is False)
    is_ = lambda row, word, status="OK", lines=None: (lambda x: x["row"] == row and x["word"] == word and x["status"] == status and (lines is None or out(x) == lines))
    a, c = "MA_h_36_2", "MC_l_36_1"
    case("効く事：1 歩だけ E に 2V/1000 → 線 1・2・4 の外、未達", a, lambda s: put(s["seam"], 9, 2 * V / 1000), is_(5, "未達", lines=["1", "2", "4"]))
    case("効く事：1 歩だけ K_n/2 → 内", a, lambda s: (put(s["phi"], 9, 0.0), put(s["seam"], 9, kk / 2)), is_(6, "条件付き"))
    case("境の外：1 歩だけ 1.01 K_n → 線 1 だけ外", a, lambda s: (put(s["phi"], 9, 0.0), put(s["seam"], 9, 1.01 * kk)), is_(5, "未達", lines=["1"]))
    case("効く事：d_n = Φ_n/2 → 線 1 は内、線 1a が外", a, lambda s: put(s["d"], 9, 0.0005 / 720), is_(5, "未達", lines=["1a"]))
    case("線 3 の外（V/100 の 1.01 倍）", c, lambda s: (put(s["phi"], 9, 0.0), put(s["seam"], 9, -1.01 * V / 100)), is_(5, "未達", lines=["3"]))
    case("線 3 の内（V/100 の .99 倍）", c, lambda s: (put(s["phi"], 9, 0.0), put(s["seam"], 9, -0.99 * V / 100)), is_(6, "条件付き"))
    seam4 = lambda f: lambda s: (put(s["phi"], 9, 0.0), put(s["seam"], 9, -f * V / 1000), put(s["phi"], 19, f * V / 1000), put(s["seam"], 19, f * V / 1000))
    case("線 4 だけ外（1.01 倍、打ち消しが在っても）", a, seam4(1.01), is_(5, "未達", lines=["4"]))
    case("線 4 の内（.99 倍）", a, seam4(0.99), is_(6, "条件付き"))
    case("次の歩の L0 のずれ（継ぎ目の長さ）→ 線 1・2・4", a, lambda s: put(s["L0"], 10, LEN + 5e-5), lambda x: x["word"] == "未達" and {"1", "2", "4"} <= set(out(x)))
    case("行 3：散逸の和が V/10 より小さい（線の外も在るが、行 3 が先）", a, lambda s: (s.update(phi=[1e-9] * 720), put(s["seam"], 9, V / 100)), is_(3, "判定不能"))

    def still(s):
        f = s["phi"][0] / GAMMA; s["L0"][:] = [LEN - n * f for n in range(720)]; s["L1"][:] = [LEN - (n + 1) * f for n in range(720)]
    case("行 3：E の幅が V/10 より小さい（散逸を表面が払う）", a, still, is_(3, "判定不能"))
    case("行 4：ΣK_n > V/10000（線の外も在るが、行 4 が先）", a, lambda s: (s.update(n_pts=10 ** 9), put(s["seam"], 9, V / 500)), is_(4, "判定不能"))
    no = {k: {"pass": None} for k in Y.LINES}; big = dict(V=V, sum_phi=V, E_range=V, sum_K=0.0)
    check("行 8：線の内外が決まらない → 判定不能", Y.m4_word(big, no)[:2] == (8, "判定不能") and Y.m4_word(dict(big, V=math.nan), {k: {"pass": True} for k in Y.LINES})[:2] == (8, "判定不能"))
    # --- 止まった・欠け ---
    cut = lambda *tail: (lambda s: s.update(rows=lambda q: q[:300] + list(tail))); rec = lambda k, f: (lambda s: s.update(rows=lambda q: (f(q[2 + k]["rec"]), q)[1]))
    case("M4 の died（停止の線）→ FAIL、行 2 未達", c, cut(dict(died=298, why="RuntimeError: stop line not reached")), is_(2, "未達", "FAIL", []))
    case("M4 の died（面積ほかの訳）→ FAIL", a, cut(dict(died=298, why="points outside, phase area, or a number that is not finite")), is_(2, "未達", "FAIL", []))
    case("M4 の died で頭の設定も違う → FAIL のまま、note に書く", a, lambda s: (cut(dict(died=298, why="x"))(s), s["head"].update(muL=0.02)), lambda x: is_(2, "未達", "FAIL")(x) and "頭の設定も合わない" in x["note"])
    case("M4 の NaN（died なし）→ FAIL、行 2", a, rec(7, lambda q: q["E_step"].update(after=float("nan"))), is_(2, "未達", "FAIL"))
    case("M4 の NaN と欄の欠け → 行 1 が先", a, rec(7, lambda q: (q["E_step"].update(after=float("nan")), q["kn"].pop("work_e"))), lambda x: is_(1, "判定不能", "INVALID")(x) and "欄の欠け：kn.work_e" in x["note"] and "NaN" in x["note"] and "E_step.after" in x["note"])
    case("終わりの行が無い → NOT RUN", a, cut(), is_(1, "判定不能", "NOT RUN"))
    case("paused で終わる → NOT RUN", a, cut(dict(paused=298)), is_(1, "判定不能", "NOT RUN"))
    case("書きかけの died の行 → FAIL", a, cut('{"died": 298, "wh'), is_(2, "未達", "FAIL"))
    bad = is_(1, "判定不能", "INVALID", [])
    case("done は在るが歩が足りない", a, cut(dict(done=True, E_next=[0.0, 0.0])), bad)
    case("歩が 1 つ欠ける", a, lambda s: s.update(rows=lambda q: q[:50] + q[51:]), bad)
    case("欄が欠ける（dA）", a, rec(7, lambda q: q["kn"].pop("dA")), bad); case("E_next が無い", a, lambda s: s.update(rows=lambda q: q[:-1] + [dict(done=True)]), bad)
    case("外力の仕事が 0 でない", a, rec(7, lambda q: q.update(work=1e-9)), bad); case("読めない行", a, lambda s: s.update(rows=lambda q: q[:5] + ["{x"] + q[5:]), bad)
    for k, v in dict(hyou="0" * 64, muH=0.02, tau=1 / 640, center=[0.5, 0.5], ten=256, M=640, N=24, U=[0.1, 0.0], force=True, kn=False, kazu=dict(file="x"), DEEP=1, sha256={}, start_sha256="0" * 64, load=True, CQ=0.02, NTH=64).items(): case(f"頭の {k} が違う", a, lambda s: s["head"].update({k: v}), bad)
    case("256 点の組が 64 点で流れた", c, lambda s: s["head"].update(ten=64), bad)
    case("状態のファイルが欠ける", a, lambda s: s.update(more=lambda d: os.remove(d + "/st_500.npz")), bad); case("deguchi.json が無い", a, lambda s: s.update(more=lambda d: os.remove(d + "/deguchi.json")), bad)

    def other(d):
        with open(d + "/deguchi.json") as f: j = json.load(f)
        j["log_sha256"] = "0"
        with open(d + "/deguchi.json", "w") as f: json.dump(j, f)
    case("log の SHA-256 が違う", a, lambda s: s.update(more=other), bad)
    keep_start = mk.start[a]; mk.start[a] = keep_start[1] + (keep_start[0] - keep_start[1]) * np.exp(1e-6j), keep_start[1]          # 1e-6 だけ回す
    mk.write(dan2, a, base[a]); x = Y.read_run(f"{dan2}/{a}", a, ksha); check("始めの曲線が表の形でない", x["status"] == "INVALID" and "表のゆがめた滴" in x["why"], x["why"]); mk.start[a] = keep_start; mk.write(dan2, a, base[a])
    # --- S ---
    b, b3 = "S2_l_36_2", "S3_h_36_1"; B, B3 = mk.bn[b], mk.bn[b3]; e36 = 0.5 * B; US = math.sqrt(GAMMA / R) / 1000; ok = lambda x: x["word"] is None and x["row"] is None and out(x) == []
    case("線 7：1.03 B_N → 外", b3, lambda s: put(s["u"], 720, 1.03 * B3), is_(4, "未達", lines=["7"])); case("線 7：1.01 B_N → 内", b3, lambda s: put(s["u"], 720, 1.01 * B3), ok)
    case("線 7：速さ 1.01 U/1000 → 外", b3, lambda s: put(s["spd"], 1, 1.01 * US), is_(4, "未達", lines=["7"])); case("線 7：速さ .99 U/1000 → 内", b3, lambda s: put(s["spd"], 1, 0.99 * US), ok)
    c3, z3 = mk.start[b3]; sc = lambda f: z3 + (c3 - z3) * f
    t = 2 * np.pi * np.arange(24) / 24; t = t + 0.02 * np.sin(2 * t + 0.7); hump = mk.coef(z3 + R * (1 + 3e-5 * np.cos(2 * t)) * np.exp(1j * t)); hump = z3 + (hump - z3) * math.sqrt(Y.A1.Curve(c3).A / Y.A1.Curve(hump).A)
    case("線 8：面積だけ（1e-11）", b3, lambda s: s["curves"].update({100: sc(1 + 5e-12)}), lambda x: is_(4, "未達", lines=["8"])(x) and x["katachi_max"] < 1e-5 and max(x["p_RA_max"], x["p_nominalR_max"]) < 1e-6 and x["menseki_max"] > 1e-12)
    case("線 8：形", b3, lambda s: s["curves"].update({100: hump}), lambda x: is_(4, "未達", lines=["8"])(x) and x["katachi_max"] > 1e-5)
    case("線 8：圧力の名目の R だけ外（面積も外）", b3, lambda s: s["curves"].update({k: sc(1 + min(k, 4) * 0.6e-6) for k in range(1, 721)}), lambda x: is_(4, "未達", lines=["8"])(x) and x["p_RA_max"] <= 1e-6 < x["p_nominalR_max"] and "割れた" in x["note"])
    case("線 8：圧力の R_A だけ外（面積も外）", b3, lambda s: s["curves"].update({99: sc(1 + 1.5e-6), 100: sc(1 - 1.5e-6)}), lambda x: is_(4, "未達", lines=["8"])(x) and x["p_nominalR_max"] <= 1e-6 < x["p_RA_max"])
    case("cells が替わる歩：内のまま、note に書く", b3, lambda s: s.update(cells_from=100), lambda x: ok(x) and "cells" in x["note"])
    case("S の died → INVALID、行 1 判定不能（M4 の補いは当てない）", b3, cut(dict(died=298, why="x")), bad); case("S の NaN → INVALID", b3, rec(3, lambda q: q.update(u_rho=float("nan"))), bad)
    case("S の終わりの行が無い → NOT RUN", b3, cut(), is_(1, "判定不能", "NOT RUN")); case("B_N が合わない", b3, lambda s: s.update(bn=1 + 1e-9), bad); case("S3 の粘性が入れ替わっている", b3, lambda s: s["head"].update(muL=1e-4, muH=0.01), bad)
    # --- 窓と傾き（段 1 の側を替える） ---
    e, z = b.replace("_36_", "_24_"), "S0_l_24_1"; slope = lambda p: (lambda s: s.update(u=[e36 * 1.5 ** p] * 321))
    case("傾き 1.9 → 外でない。語はまだ", e, slope(1.9), ok, b); case("傾き 1.8 の少し上 → 外でない", e, slope(1.8 + 1e-9), ok, b)
    case("傾き 1.7 → 行 6 未達", e, slope(1.7), is_(6, "未達", lines=["6"]), b); case("傾き 1.8 の少し下 → 行 6 未達", e, slope(1.8 - 1e-9), is_(6, "未達", lines=["6"]), b)
    case("格子 24 の 81 歩めは傾きに入れない（1.7 のまま）", e, lambda s: (slope(1.7)(s), put(s["u"], 81, e36 * 1.5 ** 4)), is_(6, "未達", lines=["6"]), b)
    case("格子 24 の 80 歩めは傾きに入れる", e, lambda s: (slope(1.7)(s), put(s["u"], 80, e36 * 1.5 ** 4)), ok, b)
    case("格子 24 が 1e-11 以下 → 行 2", e, lambda s: s.update(u=[1e-11] * 321), is_(2, "判定不能"), b)
    Fof = lambda u: 180 * (3e-16 + g(720, 36)) + 10 * u; edge = (e36 / 100 - Fof(0)) / 10
    case("100F が値の少し上 → 行 5 読めない", z, lambda s: s.update(u=[edge * 1.001] * 321), is_(5, "判定不能"), b); case("100F が値の少し下 → 読める", z, lambda s: s.update(u=[edge * 0.999] * 321), ok, b)
    case("S0 の時刻 .25 より後は F に入れない", z, lambda s: put(s["u"], 81, 1e-9), ok, b)
    case("S0 が欠ける → 行 1 判定不能", z, cut(), is_(1, "判定不能"), b); case("格子 24 の S2 が欠ける → 行 1", e, rec(3, lambda q: q.pop("u_rho")), is_(1, "判定不能"), b)
    case("自分の e_n が大きい（100F = 5.4e-7）→ 行 5", b, lambda s: s.update(dual=1e-11), is_(5, "判定不能")); case("自分の 181 歩からの値は傾きに入れず、線 7 には入る", b, lambda s: put(s["u"], 181, 1.03 * B), lambda x: is_(4, "未達", lines=["7"])(x) and math.isclose(x["mado"]["u36"], e36, rel_tol=1e-12))
    case("格子 36 が 1e-11 以下 → 丸めに届いた。語はまだ", b, lambda s: s.update(u=[1e-11] * 721), lambda x: ok(x) and x["mado"]["state"] == "丸めに届いた")
    # --- 主の決め（KETTEI_dan2.md、de027fd4）で足した所 ---
    def nan_in(name, key, *gone):
        def go(d):
            with np.load(f"{d}/{name}") as h: q = {i: np.array(h[i]) for i in h.files}
            q[key] = q[key] * np.nan; os.remove(f"{d}/{name}"); np.savez(f"{d}/{name}", **q)          # 先に消す（hard link の相手を替えない）
            for v in gone: os.remove(f"{d}/{v}")
        return lambda s: s.update(more=go)
    fail = is_(2, "未達", "FAIL", []); both = lambda x: bad(x) and "NaN" in x["note"]
    case("決め 6：M4 の状態の NaN（s の y1）→ 行 2 未達", a, nan_in("s_400.npz", "y1"), lambda x: fail(x) and "s_400.npz" in x["note"]); case("決め 6：M4 の状態の NaN（st の cm）→ 行 2 未達", c, nan_in("st_400.npz", "cm"), fail)
    case("決め 6：状態の NaN と別の状態の欠け → 行 1、NaN を note に書く", a, nan_in("s_400.npz", "y1", "s_401.npz"), both); case("状態の NaN と deguchi.json の欠け → 行 1、note に書く", a, nan_in("s_400.npz", "y1", "deguchi.json"), both)
    case("S の状態の NaN（ym）→ 行 1", b3, nan_in("st_400.npz", "ym"), bad)
    case("決め 10：M4 の記録の area が状態の曲線と違う", a, rec(9, lambda q: q.update(area=q["area"] * (1 + 1e-6))), bad); case("決め 10：log の cells が状態と違う（M4）", a, rec(9, lambda q: q.update(cells=[1, 0])), bad); case("決め 10：log の cells が状態と違う（S）", b3, rec(9, lambda q: q.update(cells=[1, 0])), bad)
    case("M4 で cells が替わる歩：内のまま、欄に出す", a, lambda s: s.update(cells_from=700), lambda x: is_(6, "条件付き")(x) and x["cells_ga_0_de_nai_ho"] == list(range(700, 721)))
    aite = is_(1, "判定不能", "OK", [])
    for q, n in ((z, "S0"), (e, "S2 の格子 24")):
        case(f"決め 8・9：相手（{n}）の died → 行 1", q, cut(dict(died=298, why="x")), aite, b); case(f"決め 8・9：相手（{n}）の u_rho の NaN → 行 1", q, rec(200, lambda r: r.update(u_rho=float("nan"))), aite, b)
        case(f"決め 8・9：相手（{n}）の頭が違う → 行 1", q, lambda s: s["head"].update(muL=0.02), aite, b); case(f"決め 8・9：相手（{n}）の log の SHA-256 が違う → 行 1", q, lambda s: s.update(more=other), aite, b)
        case(f"決め 8・9：相手（{n}）の deguchi.json が無い → 行 1", q, lambda s: s.update(more=lambda d: os.remove(d + "/deguchi.json")), aite, b)
        case(f"相手（{n}）の gate.jsonl と状態が無くても読む（開かないので）", q, lambda s: s.update(more=lambda d: [os.remove(f"{d}/{v}") for v in os.listdir(d) if v not in ("log", "deguchi.json")]), ok, b)
    sp = dict(base[b], u=list(base[b]["u"])); put(sp["u"], 200, 1.03 * B); mk.write(dan2, b, sp); r2 = dict(reads["S"]); r2[b] = Y.read_run(f"{dan2}/{b}", b, ksha); mk.write(dan2, b, base[b])
    low = dict(r2[e], data=dict(state=[dict(u=1e-11)] * 321)); x = Y.judge_run(b, dict(r2, **{e: low}))[0]; check("決め 7：線 7 の外と、相手が 1e-11 以下 → 行 4 が先、線 6 は null", is_(4, "未達", lines=["7"])(x) and x["lines"]["6"]["pass"] is None, x)
    gone = dict(r2[e], status="NOT RUN", why="x", data=None); x = Y.judge_run(b, dict(r2, **{e: gone}))[0]; check("線 7 の外と、相手の欠け → 行 4 が先、欠けは note に書く", is_(4, "未達", lines=["7"])(x) and "窓も当てられない" in x["note"], x)
    # --- 主の決め 11〜15（KETTEI_dan2.md、887a2780） ---
    def edit_json(key, value=None):
        """deguchi.json の欄を替える（value が None なら欄を消す）"""
        def go(d):
            with open(d + "/deguchi.json") as h: j = json.load(h)
            if value is None: del j[key]
            else: j[key] = value
            with open(d + "/deguchi.json", "w") as h: json.dump(j, h)
        return go

    def gate_short(d):
        """gate.jsonl の歩を 1 つ落とし、deguchi.json の SHA-256 は合わせる"""
        with open(d + "/gate.jsonl") as h: l = h.readlines()
        with open(d + "/gate.jsonl", "w") as h: h.writelines(l[:-1])
        edit_json("gate_sha256", sha(d + "/gate.jsonl"))(d)
    gone = lambda n: (lambda d: os.remove(f"{d}/{n}"))
    lognan = rec(7, lambda q: q["E_step"].update(after=float("nan")))          # rows を替える
    nolines = lambda q: [r for r in q if "lines" not in r]

    def both_(*edits):
        """log の NaN と、ほかの替え（rows の関数は重ねる）"""
        def go(s):
            lognan(s); first = s["rows"]
            for kind, v in edits:
                if kind == "rows": first = (lambda a, b: lambda q: b(a(q)))(first, v)
                elif kind == "more": s["more"] = v
                elif kind == "sp": v(s)
            s["rows"] = first
        return go

    def each(f):
        return lambda q: (f(q[2 + 9]["rec"]), q)[1]
    fails = lambda *words: (lambda x: fail(x) and "log の欄" in x["note"] and "E_step.after" in x["note"] and all(w in x["note"] for w in words))
    case("決め 11：log の NaN と状態のファイルの欠け → 行 2、欠けは note", a, both_(("more", gone("st_500.npz"))), fails("状態のファイルの欠け", "st_500.npz"))
    case("決め 11：log の NaN と deguchi.json の欠け → 行 2", a, both_(("more", gone("deguchi.json"))), fails("欠けと違い", "FileNotFoundError"))
    case("決め 11：log の NaN と gate.jsonl の欠け → 行 2", a, both_(("more", gone("gate.jsonl"))), fails("欠けと違い", "FileNotFoundError"))
    case("決め 11：log の NaN と記録の area の違い → 行 2", a, both_(("rows", each(lambda q: q.update(area=q["area"] * (1 + 1e-6))))), fails("記録の area"))
    case("決め 11：log の NaN と cells の違い → 行 2", a, both_(("rows", each(lambda q: q.update(cells=[1, 0])))), fails("cells が合わない"))
    case("決め 11：log の NaN と work の違い → 行 2", a, both_(("rows", each(lambda q: q.update(work=1e-9)))), fails("外力の仕事"))
    case("決め 11・13：log の NaN と lines の行の欠け → 行 2", a, both_(("rows", nolines)), fails("lines の行が無い"))
    case("決め 11・13：log の NaN と gate.jsonl の歩の欠け → 行 2", a, both_(("more", gate_short)), fails("gate.jsonl の歩"))
    case("決め 11・13：log の NaN と deguchi.json の log_sha256 の欄の欠け → 行 2", a, both_(("more", edit_json("log_sha256"))), fails("SHA-256 が log と違う"))
    case("決め 11：log の欄の欠けが在れば行 1（ファイルの欠けと一緒でも）、NaN は note", a, both_(("rows", each(lambda q: q["kn"].pop("dA"))), ("more", gone("deguchi.json"))), lambda x: bad(x) and "欄の欠け：kn.dA" in x["note"] and "E_step.after" in x["note"])
    nan0 = nan_in("s_000.npz", "c1")          # 書いた後に状態だけを NaN にする（log の area は有限のまま）
    case("決め 12：始めの曲線の NaN → 行 2（start_sha256 の違いは欠けに数えない）", a, nan0, lambda x: fail(x) and "s_000.npz" in x["note"] and "head の始めと違う" not in x["note"])
    case("決め 12・11：始めの曲線の NaN と log の NaN → 行 2、start_sha256 の違いを書かない", a, both_(("sp", nan0)), lambda x: fails("s_000.npz")(x) and "head の始めと違う" not in x["note"])
    case("決め 13：M4 の gate.jsonl の歩が欠ける（SHA-256 は合う）→ 行 1", a, lambda s: s.update(more=gate_short), lambda x: bad(x) and "gate.jsonl の歩" in x["note"])
    case("決め 13：S の gate.jsonl の歩が欠ける → 行 1", b3, lambda s: s.update(more=gate_short), bad)
    case("決め 13：M4 の lines の行が無い → 行 1", a, lambda s: s.update(rows=nolines), bad)
    for k, v in (("name", "x"), ("steps", 1), ("log_sha256", None)):
        case(f"決め 13：M4 の deguchi.json の {k} → 行 1", a, lambda s: s.update(more=edit_json(k, v)), bad)

    def bn_name(d):
        with open(d + "/bn.json") as h: j = json.load(h)
        j["name"] = "x"
        with open(d + "/bn.json", "w") as h: json.dump(j, h)
    case("決め 13：S の bn.json の name → 行 1", b3, lambda s: s.update(more=bn_name), bad)
    for q, n in ((z, "S0"), (e, "S2 の格子 24")):
        for k, v in (("name", "x"), ("steps", 1)):
            case(f"決め 13：相手（{n}）の deguchi.json の {k} → 行 1", q, lambda s: s.update(more=edit_json(k, v)), aite, b)
        case(f"決め 13：相手（{n}）の lines の行が無い → 行 1", q, lambda s: s.update(rows=nolines), aite, b)
        case(f"決め 13：相手（{n}）の head の start_sha256 が無い → 行 1", q, lambda s: s["head"].update(start_sha256=None), aite, b)
    case("決め 14：died の走りの状態の NaN も note", a, lambda s: (cut(dict(died=298, why="x"))(s), nan_in("s_100.npz", "y1")(s)), lambda x: fail(x) and "s_100.npz" in x["note"])
    case("決め 14：S の died と log の NaN → 行 1、note", b3, cut(dict(rec=dict(k=298, u_rho=float("nan"))), dict(died=298, why="x")), lambda x: bad(x) and "u_rho" in x["note"])
    case("決め 14：終わりの行が無い走りの状態の NaN も note", a, lambda s: (cut()(s), nan_in("s_100.npz", "y1")(s)), lambda x: is_(1, "判定不能", "NOT RUN")(x) and "s_100.npz" in x["note"])
    case("決め 14：頭が違って止まる前にも状態の NaN を note", a, lambda s: (s["head"].update(muL=0.02), nan_in("s_100.npz", "y1")(s)), lambda x: bad(x) and "s_100.npz" in x["note"])
    case("決め 14：欄の欠けで止まる時も状態の NaN を note", a, lambda s: (rec(7, lambda q: q["kn"].pop("dA"))(s), nan_in("s_100.npz", "y1")(s)), lambda x: bad(x) and "s_100.npz" in x["note"])
    case("決め 14：使わない欄の NaN（e_L）は語も note も替えない", a, rec(7, lambda q: q.update(e_L=float("nan"))), lambda x: is_(6, "条件付き")(x) and "NaN" not in x["note"])
    case("決め 14：相手の u_rho の NaN は S2 の note に出る", z, rec(200, lambda r: r.update(u_rho=float("nan"))), lambda x: aite(x) and "NaN" in x["note"] and "u_rho" in x["note"], b)
    case("決め 15：相手が使えない S2 の complete は false", z, cut(), lambda x: aite(x) and x["complete"] is False, b)
    x = Y.judge_run(b, dict(r2, **{e: dict(r2[e], status="NOT RUN", why="x", data=None)}))[0]; check("決め 15：線 7 の外（行 4）でも相手が使えなければ complete は false", is_(4, "未達", lines=["7"])(x) and x["complete"] is False, x)
    x = Y.judge_run(b, r2)[0]; check("決め 15：相手が使える S2 の complete は true", x["complete"] is True, x)
    case("S の head の center の違い → 行 1", b3, lambda s: s["head"].update(center=[0.5, 0.51]), lambda x: bad(x) and "center" in x["note"])          # S3_h の表の中心は (.5, .5)
    # --- 主の決め 20〜25（KETTEI_dan2.md、f765570c） ---
    bu[0] = 1; nanv = float("nan")
    rows_ =lambda g: (lambda s: s.update(rows=lambda q: (g(q), q)[1]))          # 行の並びをその場で替える
    lack = lambda *words: (lambda x: bad(x) and "欄の欠け" in x["note"] and all(w in x["note"] for w in words))
    words_ = lambda *words: (lambda x: bad(x) and all(w in x["note"] for w in words))
    # 決め 20
    kakeru = [("歩の E", lambda q: q[2 + 9]["rec"].pop("E"), "E"), ("歩の dsurf", lambda q: q[2 + 9]["rec"].pop("dsurf"), "dsurf"), ("歩 0 の E", lambda q: q[2]["rec"].pop("E"), "E"),
              ("head の drop", lambda q: q[0]["head"].pop("drop"), "head.drop"), ("head の kind", lambda q: q[0]["head"].pop("kind"), "head.kind"), ("head の pos", lambda q: q[0]["head"].pop("pos"), "head.pos"),
              ("head の muL", lambda q: q[0]["head"].pop("muL"), "head.muL"), ("短い cells", lambda q: q[2 + 9]["rec"].update(cells=[0]), "cells.1"), ("短い center", lambda q: q[0]["head"].update(center=[0.5]), "head.center"), ("短い U", lambda q: q[0]["head"].update(U=[]), "head.U")]
    for label, g, w in kakeru:
        case(f"決め 20：M4 の{label}の欠け → 行 1", a, rows_(g), lack(w)); case(f"決め 20：S の{label}の欠け → 行 1", b3, rows_(g), lack(w))
        case(f"決め 20・22：M4 の{label}の欠けと log の NaN → 行 1、NaN は note", a, both_(("rows", lambda q, g=g: (g(q), q)[1])), lack(w, "NaN"))
    # 決め 21
    def gate_as(f):
        """gate.jsonl の歩の並びを替え、deguchi.json の SHA-256 は合わせる"""
        def go(d):
            with open(d + "/gate.jsonl") as h: l = h.readlines()
            with open(d + "/gate.jsonl", "w") as h: h.writelines(f(l))
            edit_json("gate_sha256", sha(d + "/gate.jsonl"))(d)
        return go
    gates = [("余りの歩 5", lambda l: l[:1] + ['{"k": 5}\n'] + l[1:]), ("重なり", lambda l: l[:2] + l[1:]), ("逆順", lambda l: l[::-1])]
    for label, g in gates:
        case(f"決め 21：M4 の gate.jsonl の歩の{label} → 行 1", a, lambda s: s.update(more=gate_as(g)), words_("gate.jsonl の歩")); case(f"決め 21：S の gate.jsonl の歩の{label} → 行 1", b3, lambda s: s.update(more=gate_as(g)), words_("gate.jsonl の歩"))
        case(f"決め 22：M4 の log の NaN と gate.jsonl の歩の{label} → 行 2、note", a, both_(("more", gate_as(g))), fails("gate.jsonl の歩"))
    for q_, label in ((a, "M4"), (b3, "S")):
        case(f"決め 21：{label} の deguchi.json の gate_sha256 の欄の欠け → 行 1", q_, lambda s: s.update(more=edit_json("gate_sha256")), words_("SHA-256 が gate と違う"))
    case("決め 22：M4 の log の NaN と gate_sha256 の欄の欠け → 行 2、note", a, both_(("more", edit_json("gate_sha256"))), fails("SHA-256 が gate と違う"))
    nazo = [("done の行が 2 本", lambda q: q.append(dict(q[-1])), "done の行が 1 本でない"), ("2 本の done（前の方が歩の間）", lambda q: q.insert(300, dict(q[-1])), "done の行が 1 本でない"),
            ("歩の行の重なり", lambda q: q.insert(2 + 20, copy.deepcopy(q[2 + 20])), "重なり・余り"), ("歩 0 の行の重なり", lambda q: q.insert(3, copy.deepcopy(q[2])), "重なり・余り"),
            ("余りの歩 721", lambda q: q.insert(len(q) - 1, dict(rec=dict(q[-2]["rec"], k=721))), "重なり・余り"), ("歩の行の順の入れ替え", lambda q: q.insert(2 + 20, q.pop(2 + 21)), "重なり・余り"),
            ("done の後の行", lambda q: q.append(dict(note=1)), "終わりの行が最後でない"), ("done の後の歩の行", lambda q: q.append(copy.deepcopy(q[2 + 20])), "終わりの行が最後でない"),
            ("done の後の読めない行", lambda q: q.append("{x"), "終わりの行が最後でない")]
    for label, g, w in nazo:
        case(f"決め 21：M4 の{label} → 行 1", a, rows_(g), words_(w)); case(f"決め 21：S の{label} → 行 1", b3, rows_(g), words_(w))
        case(f"決め 22：M4 の log の NaN と{label} → 行 2、note", a, both_(("rows", lambda q, g=g: (g(q), q)[1])), fails(w))
    for q_, n in ((z, "S0"), (e, "S2 の格子 24")):
        for label, g, w in (nazo[0], nazo[2], nazo[6], nazo[8]):
            case(f"決め 21：相手（{n}）の{label} → 行 1", q_, rows_(g), aite, b)
    case("決め 22：余りの done の行の E_next の NaN も log の NaN → 行 2", a, rows_(lambda q: q.append(dict(done=True, E_next=[nanv, 0.0]))), lambda x: fail(x) and "E_next" in x["note"])
    case("done より前の読めない行は、log の NaN が在っても行 1", a, both_(("rows", lambda q: q[:5] + ["{x"] + q[5:])), words_("読めない行", "NaN"))
    case("歩の欠けは、log の NaN が在っても行 1", a, both_(("rows", lambda q: q[:50] + q[51:])), words_("歩の欠け", "NaN"))
    # 決め 22：head の値の違い
    for k, v in dict(hyou="0" * 64, muH=0.02, load=True, name="x", center=[0.5, 0.5], sha256={"kotei980.json": "0"}, start_sha256="0" * 64).items():
        w = "head の始めと違う" if k == "start_sha256" else k
        case(f"決め 22：M4 の log の NaN と head の {k} の違い → 行 2、note", a, both_(("sp", lambda s, k=k, v=v: s["head"].update({k: v}))), fails("欠けと違い", w))
        if k != "center": case(f"S の head の {k} の違い → 行 1", b3, lambda s: s["head"].update({k: v}), words_(w))          # center は上の組に在る
    # 決め 23
    kazu_ = [("歩の E", lambda q: q[2 + 9]["rec"].update(E=nanv), "E"), ("歩 0 の E", lambda q: q[2]["rec"].update(E=nanv), "E"), ("歩の dsurf", lambda q: q[2 + 9]["rec"].update(dsurf=nanv), "dsurf"),
             ("head の muL", lambda q: q[0]["head"].update(muL=nanv), "head.muL"), ("head の SGM", lambda q: q[0]["head"].update(SGM=nanv), "head.SGM"), ("head の CQ", lambda q: q[0]["head"].update(CQ=nanv), "head.CQ"),
             ("head の tau", lambda q: q[0]["head"].update(tau=float("inf")), "head.tau"), ("head の N", lambda q: q[0]["head"].update(N=nanv), "head.N"), ("head の center", lambda q: q[0]["head"].update(center=[nanv, 0.5]), "head.center.0")]
    for label, g, w in kazu_:
        case(f"決め 23：M4 の{label}が有限でない → 行 2", a, rows_(g), lambda x: fail(x) and w in x["note"]); case(f"決め 16・23：S の{label}が有限でない → 行 1", b3, rows_(g), words_("NaN", w))
    for q_, n in ((z, "S0"), (e, "S2 の格子 24")):
        case(f"決め 23：相手（{n}）の head の muL が NaN → 行 1", q_, lambda s: s["head"].update(muL=nanv), aite, b)
    case("決め 18：使わない head の欄の NaN は語も note も替えない", a, lambda s: s["head"].update(tsukawanai=nanv), lambda x: is_(6, "条件付き")(x) and "NaN" not in x["note"])
    # 決め 24
    for f_, label in ((1.0, "足す"), (-1.0, "引く")):
        g = lambda q, f_=f_: q[2 + 10]["rec"].update(dsurf=q[2 + 10]["rec"]["dsurf"] + f_ * V / 1000)
        case(f"決め 24：dsurf の欄だけを {label}（L0・L1 はそのまま）→ 線 1a は欄の値で決まる", a, rows_(g), is_(5, "未達", lines=["1a"]) if f_ > 0 else is_(6, "条件付き"))
    # 決め 25
    urho = lambda v: rec(200, lambda r: r.update(u_rho=v))
    owns = [("終わりの行が無い", cut(), is_(1, "判定不能", "NOT RUN")), ("died", cut(dict(died=298, why="x")), bad), ("欄の欠け", rec(3, lambda q: q.pop("u_rho")), bad), ("線 7 の外", lambda s: put(s["u"], 720, 1.03 * B), is_(4, "未達", lines=["7"]))]
    for q_, n in (() if bun in ("mae", "kata") else ((z, "S0"), (e, "S2 の格子 24"))):
        for v, vl in ((nanv, "NaN"), (float("inf"), "無限")):
            sp = copy.copy(base[q_]); urho(v)(sp); mk.write(dan1, q_, sp); pr = Y.read_dan1(f"{dan1}/{q_}", q_, ksha); mk.write(dan1, q_, base[q_])
            for label, g, exp in owns:
                sp = copy.copy(base[b]); sp["u"] = list(sp["u"]); g(sp); mk.write(dan2, b, sp); own = Y.read_run(f"{dan2}/{b}", b, ksha); mk.write(dan2, b, base[b])
                x = Y.judge_run(b, dict(reads["S"], **{b: own, q_: pr}))[0]
                check(f"決め 25：相手（{n}）の u_rho が{vl}、走りは{label} → 走りの note に書く", exp(x) and f"段 1 の相手 {q_} の u_rho に有限でない数" in x["note"], x)
    x = Y.judge_run(b, reads["S"])[0]; check("決め 25：相手が有限なら書かない", "段 1 の相手" not in x["note"], x)
    # --- 主の決め 38（KETTEI_dan2.md、d4eb9572） ---
    atai = lambda n: hashlib.sha256(mk.start[n][0].tobytes()).hexdigest()          # 始めの曲線の SHA-256（合う値）
    start = lambda v: (lambda s: s["head"].update(start_sha256=v))
    mazeru = lambda h: "".join(c.upper() if i % 2 else c for i, c in enumerate(h))
    chigau = "A" * 64
    same = lambda x: ok(x) and "head の始めと違う" not in x["note"]
    for label, f in (("大文字", str.upper), ("大文字と小文字の混ぜ", mazeru)):
        case(f"決め 38：M4 の start_sha256 が合う値の{label} → 内", a, start(f(atai(a))), lambda x: is_(6, "条件付き")(x) and "head の始めと違う" not in x["note"])
        case(f"決め 38：S の start_sha256 が合う値の{label} → 内", b3, start(f(atai(b3))), same)
    case("決め 38：M4 の start_sha256 が合わない大文字 → 行 1", a, start(chigau), words_("head の始めと違う"))
    case("決め 38：S の start_sha256 が合わない大文字 → 行 1", b3, start(chigau), words_("head の始めと違う"))
    case("決め 38：M4 の log の NaN と合う値の大文字 → 行 2、違いに書かない", a, both_(("sp", start(atai(a).upper()))), lambda x: fails()(x) and "head の始めと違う" not in x["note"])
    case("決め 38・22：M4 の log の NaN と合わない大文字 → 行 2、note", a, both_(("sp", start(chigau))), fails("head の始めと違う"))
    case("決め 38：S の合う値の大文字と線 7 の外 → 行 4", b3, lambda s: (start(atai(b3).upper())(s), put(s["u"], 720, 1.03 * B3)), is_(4, "未達", lines=["7"]))
    case("決め 38・19：S の合わない大文字と線 7 の外 → 走り自身の違いで行 1", b3, lambda s: (start(chigau)(s), put(s["u"], 720, 1.03 * B3)), words_("head の始めと違う"))
    for q_, n in ((z, "S0"), (e, "S2 の格子 24")):
        for label, v in (("合う値の大文字", atai(q_).upper()), ("合わない大文字", chigau)):          # 相手は状態を開かないので、値は照らさない
            case(f"決め 38：相手（{n}）の start_sha256 が{label} → 使える", q_, start(v), ok, b)
    for q_, n in (() if bun in ("mae", "kata") else ((z, "S0"), (e, "S2 の格子 24"))):
        for label, v in (("合う値の大文字", atai(q_).upper()), ("合わない大文字", chigau), ("16 進でない字", "G" * 64)):
            sp = copy.copy(base[q_]); sp["head"] = dict(start_sha256=v); mk.write(dan1, q_, sp); pr = Y.read_dan1(f"{dan1}/{q_}", q_, ksha); mk.write(dan1, q_, base[q_])
            sp = copy.copy(base[b]); sp["u"] = list(sp["u"]); put(sp["u"], 720, 1.03 * B); mk.write(dan2, b, sp); own = Y.read_run(f"{dan2}/{b}", b, ksha); mk.write(dan2, b, base[b])
            x = Y.judge_run(b, dict(reads["S"], **{b: own, q_: pr}))[0]
            check(f"決め 38：相手（{n}）の start_sha256 が{label}、走りは線 7 の外 → 行 4", is_(4, "未達", lines=["7"])(x) and x["complete"] is (v != "G" * 64), x)
    # --- 主の決め 40・41（KETTEI_dan2.md、e49c1b57） ---
    def reshape(name, key, how):
        """状態の 1 つの配列を、1 つ短く・長くする"""
        def go(d):
            with np.load(f"{d}/{name}") as h: q = {i: np.array(h[i]) for i in h.files}
            q[key] = q[key][:-1] if how < 0 else np.concatenate([q[key], q[key][:1]])
            os.remove(f"{d}/{name}"); np.savez(f"{d}/{name}", **q)          # 先に消す（hard link の相手を替えない）
        return go

    def mono(*gos):
        return lambda s: s.update(more=lambda d: [g(d) for g in gos])

    def nan_d(name, key):
        def go(d):
            s = {}; nan_in(name, key)(s); s["more"](d)
        return go
    katachi_ng = words_("長さ・形が記録の形と違う")
    for how, hl in ((-1, "短い"), (1, "長い")):
        for name, key in (("s_400.npz", "c1"), ("st_400.npz", "cm"), ("s_400.npz", "cells")):
            case(f"決め 40：M4 の {name} の {key} が{hl} → 行 1", a, mono(reshape(name, key, how)), katachi_ng)
            case(f"決め 40：S の {name} の {key} が{hl} → 行 1", b3, mono(reshape(name, key, how)), katachi_ng)
            case(f"決め 40：M4 の {name} の {key} が{hl}、別の状態に NaN → 行 1", a, mono(reshape(name, key, how), nan_d("s_100.npz", "y1")), lambda x: katachi_ng(x) and "s_100.npz" in x["note"])
        case(f"決め 40：M4 の始めの曲線が{hl} → 行 1", a, mono(reshape("s_000.npz", "c1", how)), katachi_ng)
        for name, key in (("s_400.npz", "y1"), ("st_400.npz", "ym")):          # 表に長さが無い：有限かだけを見る
            case(f"y1・ym は長さを照らさない：M4 の {key} が{hl} → 内", a, mono(reshape(name, key, how)), is_(6, "条件付き"))
            case(f"y1・ym は長さを照らさない：S の {key} が{hl} → 語はまだ", b3, mono(reshape(name, key, how)), ok)
    case("決め 40・22：M4 の log の NaN と cm が短い → 行 2、note", a, both_(("more", reshape("st_400.npz", "cm", -1))), fails("長さ・形が記録の形と違う"))
    # 決め 39・41
    nanst = nan_d("s_100.npz", "y1")
    chigau39 = lambda *w: (lambda x: fail(x) and "状態と記録の違い" in x["note"] and all(v in x["note"] for v in w))
    case("決め 41：状態の NaN と start_sha256 の値の違い → 行 2、note", a, lambda s: (mono(nanst)(s), s["head"].update(start_sha256="0" * 64)), chigau39("head の始めと違う"))
    case("決め 41：状態の NaN と記録の area の違い → 行 2、note", a, lambda s: (rec(9, lambda q: q.update(area=q["area"] * (1 + 1e-6)))(s), mono(nanst)(s)), chigau39("記録の area"))
    case("決め 41：状態の NaN と cells の違い → 行 2、note", a, lambda s: (rec(9, lambda q: q.update(cells=[1, 0]))(s), mono(nanst)(s)), chigau39("cells が合わない"))
    c_a, z_a = mk.start[a]; mawashi = z_a + (c_a - z_a) * np.exp(1e-6j)
    case("決め 41：状態の NaN と始めの曲線の形の違い → 行 2、note", a, lambda s: (s["curves"].update({0: mawashi}), s["head"].update(start_sha256=hashlib.sha256(mawashi.tobytes()).hexdigest()), mono(nanst)(s)), chigau39("表のゆがめた滴"))
    case("決め 41：状態の曲線の NaN だけ → 違いを書かない", a, mono(nan_d("s_400.npz", "c1")), lambda x: fail(x) and "状態と記録の違い" not in x["note"])
    # --- 主の決め 36・37（KETTEI_dan2.md、4374fe38） ---
    katachi = [("64 字の 16 進でない字", "g" * 64), ("1 字だけ 16 進でない", "0" * 63 + "z"), ("63 字", "0" * 63), ("65 字", "0" * 65), ("数", 1)]
    for q_, n in ((z, "S0"), (e, "S2 の格子 24")):
        for label, v in katachi:
            case(f"決め 36：相手（{n}）の start_sha256 が{label} → 行 1", q_, lambda s: s["head"].update(start_sha256=v), aite, b)
    case("決め 36：S の start_sha256 が 64 字の 16 進でない → 行 1", b3, lambda s: s["head"].update(start_sha256="g" * 64), words_("start_sha256"))
    case("決め 36・22：M4 の log の NaN と 16 進でない start_sha256 → 行 2、note", a, both_(("sp", lambda s: s["head"].update(start_sha256="g" * 64))), fails("欠けと違い", "start_sha256"))
    for q_, n in (() if bun in ("mae", "kata") else ((z, "S0"), (e, "S2 の格子 24"))):
        for v, vl in ((nanv, "NaN"), (float("inf"), "無限")):
            sp = copy.copy(base[q_]); sp["head"] = dict(muL=v); mk.write(dan1, q_, sp); pr = Y.read_dan1(f"{dan1}/{q_}", q_, ksha); mk.write(dan1, q_, base[q_])
            for label, g, exp in owns:
                sp = copy.copy(base[b]); sp["u"] = list(sp["u"]); g(sp); mk.write(dan2, b, sp); own = Y.read_run(f"{dan2}/{b}", b, ksha); mk.write(dan2, b, base[b])
                x = Y.judge_run(b, dict(reads["S"], **{b: own, q_: pr}))[0]
                check(f"決め 37：相手（{n}）の head の muL が{vl}、走りは{label} → 走りの note に書く", exp(x) and f"段 1 の相手 {q_} の head に有限でない数（head.muL）" in x["note"], x)
    x = Y.judge_run(b, reads["S"])[0]; check("決め 37：相手の head が有限なら書かない", "の head に有限でない数" not in x["note"], x)
    # --- 主の決め 34・35（KETTEI_dan2.md、4374fe38） ---
    nagai = lambda q: q[2 + 9]["rec"].update(cells=[0, 0, 0])
    for q_, label in ((a, "M4"), (b3, "S")):
        case(f"決め 34：{label} の歩の cells が 3 つ → 行 1", q_, rows_(nagai), words_("cells が 3 つ以上"))
    case("決め 34：M4 の log の NaN と歩の cells が 3 つ → 行 1、NaN は note", a, both_(("rows", lambda q: (nagai(q), q)[1])), words_("cells が 3 つ以上", "NaN"))
    for key in ("center", "U"):
        for v, vl in ((0.5, "数"), (None, "null"), ("x", "字"), ({"0": 0.0}, "組")):
            case(f"決め 35：M4 の head の {key} が{vl} → 行 1", a, lambda s: s["head"].update({key: v}), lack("head." + key))
        case(f"決め 35：S の head の {key} が並びでない → 行 1", b3, lambda s: s["head"].update({key: 0.5}), lack("head." + key))
        case(f"決め 35：M4 の log の NaN と head の {key} が並びでない → 行 1、NaN は note", a, both_(("sp", lambda s: s["head"].update({key: 0.5}))), lack("head." + key, "NaN"))
        case(f"決め 35：相手（S0）の head の {key} が並びでない → 行 1", z, lambda s: s["head"].update({key: 0.5}), aite, b)
    # --- 組の語 ---
    x = {n: dict(status="OK", row=6, word="条件付き") for n in Y.NAMES["M4"]}; x["MA_l_36_1"] = dict(status="NOT RUN", row=1, word="判定不能"); y = dict(x, MC_h_36_1=dict(status="OK", row=5, word="未達"))
    check("組の語：判定不能が 1 本 → 判定不能、未達も在れば未達が先", Y.sheet_word("M4", x)["word"] == "判定不能" and Y.sheet_word("M4", y)["word"] == "未達")
    # --- 戻した置き場が、始めと同じ答えか ---
    s = {n: Y.judge_run(n, Y.load("M4", dan1, dan2, ksha))[0]["word"] for n in ("MA_h_36_2",)}; check("戻した後も同じ", s["MA_h_36_2"] == "条件付き", s)
    print(f"{sum(results)}/{len(results)} 期待どおり（分：{bun or '全部'}。うち case の場合 {ban[0]}）")
    if not keep: shutil.rmtree(tmp)
    return 0 if all(results) else 1


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if v not in ("--nokosu", "--mae", "--ato", "--kata")]
    if len(a) != 3: raise SystemExit("使い方：tameshi_a2.py <一時の場所> <kotei980.json> <表> [--nokosu] [--mae | --ato | --kata]（kata：状態のファイルに関わる場合だけ）")
    bun = "mae" if "--mae" in sys.argv else "ato" if "--ato" in sys.argv else "kata" if "--kata" in sys.argv else ""
    sys.exit(main(os.path.abspath(a[0]), os.path.abspath(a[1]), os.path.abspath(a[2]), "--nokosu" in sys.argv, bun))
