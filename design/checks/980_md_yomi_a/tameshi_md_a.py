"""yomi_md_a.py（M4 の d）を、作った入力と偽の門で確かめる。実の走りは読まない。
  python -I tameshi_md_a.py <一時の場所（無いこと）> <Y の kotei980.json> <表 980_LINES_M4_d.md> [--nokosu] [--dake=場合の名の正規表現（「2 本とも内」と「③」を含める）]
一時の場所に木を作り、yomi_md_a.py の写しと、git を呼ばない偽の tools/ops/open_gate.py を置く。偽の門が使われる事を先に確かめ、外れたら何も試さない。
作った走り：P は 2.5 周期の余弦（正と負の両方）。E は両辺の式から組む（E- = E+ + 右辺 - dsurf + P - Phi）ので、両辺は丸めで合う。"""
import sys, os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import copy, hashlib, json, math, random, re, shutil, subprocess
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FAKE = '''"""偽の門（試し専用）。git を呼ばない"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
def require_open(table_version, group, repo=None):
    with open(os.path.join(HERE, "calls.txt"), "a") as f: f.write("FAKE %s %s\\n" % (table_version, group))
    with open(os.path.join(HERE, "allow.txt")) as f: ok = f.read().splitlines()
    if "%s %s" % (table_version, group) not in ok: raise SystemExit("FAKE-GATE: not permitted")
    return "0" * 40
'''
VER, GROUP = "5085c57baeff86bb292e09b184e67c7971ea7cf8", "980-M4d-256"
A, B = NAMES = ["MD_l_36_1", "MD_h_36_1"]
M, G, R, LEN, E0 = 720, 0.1, 0.26, 1.6, 0.01
AREA = ((LEN - 0.01) / 2) ** 2 / math.pi            # g (L - 2 sqrt(pi A)) = .001
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "crest", "step")); from curve import area_quad      # 状態の曲線の面積は、方式の側の式で作る（台本の式と別）
MARU = np.exp(2j * math.pi * np.arange(24) / 24); C1 = .5 + .5j + MARU * math.sqrt(AREA / area_quad(MARU))
NAN, INF = float("nan"), float("inf")
C0 = [math.cos(2 * math.pi * 2.5 * (n + .5) / M + .3) for n in range(M)]
P0 = [.01 * c / sum(max(q, 0) for q in C0) for c in C0]      # 正の仕事の和 .01、V = .01 + .001 + .01 = .021
VV, PHI = .021, .005 / M


def sha(f):
    with open(f, "rb") as h: return hashlib.sha256(h.read()).hexdigest()


def base():
    return dict(P=list(P0), phi=[PHI] * M, amari=[0.0] * M, seam=[0.0] * M, ws=[1e-17] * M, we=[-2e-17] * M, drop=[1e-20] * M, dA=[1e-18] * M, n_pts=1000, L0=[LEN] * M, L1=[LEN] * M, work=1.0)


def rows_of(name, s, meta):
    drop = name.split("_")[1]
    head = dict(name=name, kind="MD", drop=drop, pos="1", kazu=None, hyou=meta["hyou"], notes={}, ten=256, kn=True, U=[0.0, 0.0], N=36, Nc=24, M=M, r=1.0, rL=.001 if drop == "l" else 1.0, rH=1.0 if drop == "l" else .001,
                muL=.01, muH=.01, NTH=6144, SGM=G, R=R, center=[.5, .5], T=1.0, tau=1 / M, force=True, load=False, start_sha256=hashlib.sha256(C1.tobytes()).hexdigest(), sha256={"kotei980.json": meta["kotei"]})
    E = E0; rec = lambda k, E: dict(k=k, E=E, kin_U=E, area=AREA, u_rho=.01, umax_L=.02, umax_H=.01, e_L=NAN)      # e_L：線に使わない欄は nan でもよい
    rows = [dict(head=head), dict(lines=dict(curve=1.0), CQ=.01), dict(rec=rec(0, E))]
    for n in range(M):
        ds = G * (s["L1"][n] - s["L0"][n]); rhs = -2 * s["ws"][n] - s["we"][n] - s["drop"][n] + G * .5 * s["dA"][n]
        after = E + rhs + s["amari"][n] - ds + s["P"][n] - s["phi"][n]; new = after + s["seam"][n]
        r = rec(n + 1, new); r.update(cells=[0, 0], stop=dict(theta=1e-18, map=1e-18, curve=1e-18, solve=1e-18), dsurf=ds, work=s["work"] * s["P"][n], E_step=dict(before=E, after=after, visc=s["phi"][n]),
                                      kn=dict(work_s=s["ws"][n], work_e=s["we"][n], drop=s["drop"][n], mu=.5, dA=s["dA"][n], dual_s=1e-18, dual_e=1e-18, L0=s["L0"][n], L1=s["L1"][n], sg=G, n_pts=s["n_pts"], n_curve=800))
        rows.append(dict(rec=r)); E = new
    return rows + [dict(done=True, secs=1.0, cpu=1.0, peak_GB=.5, E_next=[E, 0.0])]


def jou(d, k, cells=(0, 0), c=C1):
    """歩 k の状態のファイル"""
    np.savez(f"{d}/s_{k:03d}.npz", c1=c, y1=np.zeros(3), cells=np.array(cells, int))
    if k: np.savez(f"{d}/st_{k:03d}.npz", cm=c, ym=np.zeros(3), t=0.)


def write(hon, name, s, meta, head=None, rows=None, nuku=()):
    d = f"{hon}/{name}"
    if not os.path.isdir(d):
        os.makedirs(d)
        for k in range(M + 1):
            jou(d, k)
    q = rows_of(name, s, meta); q[0]["head"].update(head or {}); [q[0]["head"].pop(x) for x in nuku]
    if rows: q = rows(q)
    with open(d + "/log", "w") as f: f.writelines((x if isinstance(x, str) else json.dumps(x)) + "\n" for x in q)
    with open(d + "/gate.jsonl", "w") as f: f.writelines(json.dumps(dict(k=k)) + "\n" for k in [1, *range(10, M + 1, 10)])
    with open(d + "/deguchi.json", "w") as f: json.dump(dict(name=name, steps=M, log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl")), f)


def rec(k, fn):
    def g(q): fn(q[2 + k]["rec"]); return q
    return g


def tasu(**kw):
    """spec の並びの i 番（歩 i+1）を置く：tasu(seam={9: 1e-5})"""
    def g(s):
        for name, v in kw.items():
            if isinstance(v, dict):
                for i, x in v.items(): s[name][i] = x
            else: s[name] = v
    return g


def main(tmp, kotei, table, keep, dake=None):
    os.makedirs(tmp)                       # 在れば止まる
    tool, ops, hon = tmp + "/tree/design/checks/980_md_yomi_a", tmp + "/tree/tools/ops", tmp + "/hon"
    os.makedirs(tool); os.makedirs(ops); os.makedirs(hon); shutil.copy(HERE + "/yomi_md_a.py", tool)
    with open(ops + "/open_gate.py", "w") as f: f.write(FAKE)
    done, last = [], {}

    def allow(*g):
        with open(ops + "/allow.txt", "w") as f: f.write("\n".join(g))

    def run(h=None, kt=None, tb=None):
        o = tmp + "/out.json"
        if os.path.exists(o): os.remove(o)
        p = subprocess.run([sys.executable, "-I", "-B", tool + "/yomi_md_a.py", h or hon, kt or kotei, tb or table, o], capture_output=True, text=True, timeout=60)
        if os.path.exists(o):
            with open(o) as f: return p, json.load(f)
        return p, None

    def check(label, ok, info=""):
        done.append(bool(ok)); print(("OK " if ok else "NG ") + label + ("" if ok else " : " + str(info)[:900]))

    # --- 門と、始まらない形
    allow(); p, q = run(h=tmp + "/nai")
    with open(ops + "/calls.txt") as f: calls = f.read().splitlines()
    check("偽の門が使われ、表の版と組の名で 1 回呼ばれ、断ると出力が無い", p.returncode == 1 and q is None and calls == [f"FAKE {VER} {GROUP}"] and "FAKE-GATE" in p.stderr, p.stderr)
    if not done[-1]: raise SystemExit("偽の門が使われていない：止める")
    allow("cda161667c80a5208f7cf85c57c653155624541b 980-M4abc-256-dan2", f"{VER} 980-M4abc-256-dan2", f"cda161667c80a5208f7cf85c57c653155624541b {GROUP}"); p, q = run(h=tmp + "/nai")
    check("ほかの組・ほかの表の許しでは開かない", p.returncode == 1 and q is None and "FAKE-GATE" in p.stderr, p.stderr)
    allow(f"{VER} {GROUP}")
    p, q = run(tb=kotei); check("表の SHA-256 が違う：走りを読まずに止まる", p.returncode == 1 and q is None and "渡した表" in p.stderr, p.stderr)
    with open(kotei) as f: kz = json.load(f)
    bad = copy.deepcopy(kz); bad["M"]["chikara"]["v"]["C"] = 2.0
    with open(tmp + "/bad.json", "w") as f: json.dump(bad, f)
    p, q = run(kt=tmp + "/bad.json"); check("力の数を替えた kotei980.json：走りを読まずに止まる", p.returncode == 1 and q is None and "kotei980.json" in p.stderr, p.stderr)
    v = lambda *k: __import__("functools").reduce(lambda a, b: a[b], k, kz)["v"]
    check("版 Y の kotei980.json の数が、表の 1 節と台本の定数に合う", v("M", "chikara") == dict(C=3.0, k=1, a=.2, b=.7, shuki=.4, iso=.3) and v("ten", "M4") == 256 and v("M", "T") == 1.0 and v("M", "R") == R and v("kyotsu", "mitsudohi") == 1000 and round(36 * 36 / v("kyotsu", "tau_h2")) == M
          and all((v("M", d, "rho_omoi"), v("M", d, "mu"), v("M", d, "gamma")) == (1.0, .01, G) for d in "lh") and v("hyou", "Md") == sha(table) and v("hyou_han", "Md") == VER + ":design/checks/980_LINES_M4_d.md")

    meta = dict(hyou=sha(table), kotei=sha(kotei))
    p, q = run(); check("2 本とも log が無い：語を付けない", q and q["kumi"]["word"] is None and "2 本とも log が無い" in q["kumi"]["note"] and all(x["fuda"] == "NOT RUN" for x in q["runs"].values()), p.stderr or q)
    for n in NAMES: write(hon, n, base(), meta)
    for n in ("MD_l_24_1", "MA_l_36_1", "MD_h_36_2"): os.makedirs(f"{hon}/{n}"); os.mkfifo(f"{hon}/{n}/log")      # 開けば止まらなくなる物

    def case(label, edits, expect):
        if dake and not re.search(dake, label): return
        """edits：名 -> dict(spec=…, head=…, rows=…, after=置き場を受けて直し、戻す関数を返す)"""
        modosu = []
        for n, kw in edits.items():
            kw = dict(kw); s = base(); kw.pop("spec", lambda s: None)(s); after = kw.pop("after", None); write(hon, n, s, meta, **kw)
            if after: modosu.append(after(f"{hon}/{n}"))
        p, q = run()
        try: ok = q is not None and expect(q["runs"], q["kumi"])
        except (KeyError, TypeError) as e: ok, p.stderr = False, repr(e) + p.stderr
        info = p.stderr or q and [q["kumi"], [{k: v for k, v in x.items() if k != "retsu"} for x in q["runs"].values()]]
        check(label, ok, info); last["q"] = q
        for f in modosu: f()
        for n in edits: write(hon, n, base(), meta)

    fu = lambda x: (x["fuda"], x["row"], x["word"])
    soto = lambda x: sorted(k for k, v in x["lines"].items() if not v["pass"])
    F2, F5, INV, NR, PASS, AT = ("FAIL", 2, "未達"), ("FAIL", 5, "未達"), ("INVALID", 1, "判定不能"), ("NOT RUN", None, "判定不能"), ("PASS", None, None), ("ATAMA", None, None)
    is_ = lambda f, w, *ji: (lambda r, k: fu(r[A]) == f and k["word"] == w and all(j in json.dumps([r[A]["wake"], r[A]["naraberu"], r[A]["chigau"]], ensure_ascii=False) for j in ji))
    out = lambda lines, *ji: (lambda r, k: soto(r[A]) == lines and is_(F5, "未達", *ji)(r, k))

    # --- 全部の内
    case("2 本とも内：PASS、組は語を付けず「条件付き か 達成済み」。ほかの置き場（FIFO）は開かない", {}, lambda r, k: set(r) == set(NAMES) and all(fu(x) == PASS and soto(x) == [] and x["ryou"]["ryouhen"]["au"] for x in r.values()) and k["word"] is None and "条件付き か 達成済み" in k["note"])
    q = last["q"]; u = q["runs"][A]["ryou"]
    check("V の内訳と、必ず添える字", math.isclose(u["V"], VV, rel_tol=1e-9) and math.isclose(u["V_uchiwake"]["E_0"], .01) and math.isclose(u["V_uchiwake"]["hyoumen"], .001, rel_tol=1e-9) and math.isclose(u["V_uchiwake"]["sei_no_shigoto"], .01, rel_tol=1e-9) and len(q["soeru_ji"]) == 6 and "基の設定" in q["soeru_ji"][0] and "出していない" in q["sougoto_E"], u)
    P_ = lambda i: P0[i]
    # --- 元の紙の「効く事の確かめ」3 つ、線の内と外
    case("1 歩だけ E に 2V/1000 を足す：FAIL", {A: dict(spec=tasu(seam={9: 2 * VV / 1000}))}, lambda r, k: fu(r[A]) == F5 and {"1", "2", "4"} <= set(soto(r[A])) and k["word"] == "未達")
    K1 = (2 * E0 + 2 * G * LEN) * 2600 * 2.0 ** -53
    case("1 歩だけ d_n に K_n/2：PASS", {A: dict(spec=tasu(amari={0: K1 / 2}))}, lambda r, k: fu(r[A]) == PASS and r[A]["retsu"]["d"][0] > .4 * r[A]["retsu"]["K"][0])
    case("1 歩だけ d_n = Φ_n/2 > K_n：線 1a だけ外", {A: dict(spec=tasu(amari={9: PHI / 2}, seam={9: -PHI / 2}))}, out(["1a"], "線 1a の外：歩 10 から 1 歩"))
    case("線 1 だけ外（散逸 0 の歩に 1e-9 の継ぎ目）", {A: dict(spec=tasu(phi={9: 0.0}, seam={9: 1e-9}))}, out(["1"], "線 1 の外：歩 10"))
    case("線 2 と 4 が外", {A: dict(spec=tasu(phi={9: 3e-5}, seam={9: 2.5e-5}))}, out(["2", "4"]))
    case("線 3 だけ外", {A: dict(spec=tasu(phi={9: 0.0}, seam={9: -2.5e-4}))}, out(["3"], "線 3 の外：歩 10"))
    case("線 4 だけ外", {A: dict(spec=tasu(phi={9: 0.0, 19: 3e-5}, seam={9: -2.5e-5, 19: 2.5e-5}))}, out(["4"], "線 4 の外：歩 20"))
    case("中が重い滴だけ線 1 の外：未達で、組を名指す", {B: dict(spec=tasu(phi={9: 0.0}, seam={9: 1e-9}))}, lambda r, k: fu(r[A]) == PASS and fu(r[B]) == F5 and k["word"] == "未達" and B in k["note"])
    case("外力の仕事の分だけ E が増える歩は、線 1 の内（P を右辺に置く）", {}, lambda r, k: soto(r[A]) == [] and max(b - a for a, b in zip([E0] + r[A]["retsu"]["E_plus"], r[A]["retsu"]["E_plus"])) > 1e-5)
    # --- ① 両辺
    case("①P を落とした記録（work = 0）：両辺が合わない", {A: dict(spec=tasu(work=0.0))}, lambda r, k: not r[A]["ryou"]["ryouhen"]["au"] and r[A]["ryou"]["ryouhen"]["awanai_kazu"] > 700)
    case("①P の符号を逆にした記録：両辺が合わない", {A: dict(spec=tasu(work=-1.0))}, lambda r, k: not r[A]["ryou"]["ryouhen"]["au"] and r[A]["ryou"]["ryouhen"]["awanai_kazu"] > 700)
    # --- ② 行 3・行 4 のすぐ下とすぐ上
    def fu_shigoto(x):
        """負の仕事の和を x（V に対する比）にする"""
        def g(s): w = sum(max(-p, 0) for p in s["P"]); s["P"] = [p if p > 0 else p * x * VV / w for p in s["P"]]
        return g
    case("②負の仕事の和が V/10 のすぐ下：行 3 判定不能", {A: dict(spec=fu_shigoto(.1 - 1e-7))}, is_(("試しにならない", 3, "判定不能"), "判定不能", "負の仕事"))
    case("②負の仕事の和が V/10 のすぐ上：次の行へ（PASS）", {A: dict(spec=fu_shigoto(.1 + 1e-7))}, is_(PASS, None))
    case("②すぐ上で線 1 の外：行 5", {A: dict(spec=lambda s: (fu_shigoto(.1 + 1e-7)(s), tasu(phi={9: 0.0}, seam={9: 1e-9})(s)))}, out(["1"]))
    case("②すぐ下で線 1 の外：行 3 が先で、外れは並べる", {A: dict(spec=lambda s: (fu_shigoto(.1 - 1e-7)(s), tasu(phi={9: 0.0}, seam={9: 1e-9})(s)))}, is_(("試しにならない", 3, "判定不能"), "判定不能", "線 1 の外"))
    case("散逸の和が V/10 のすぐ下：行 3", {A: dict(spec=tasu(phi=[(.1 - 1e-7) * VV / M] * M))}, is_(("試しにならない", 3, "判定不能"), "判定不能", "散逸の和"))
    case("散逸の和が V/10 のすぐ上：PASS", {A: dict(spec=tasu(phi=[(.1 + 1e-7) * VV / M] * M))}, is_(PASS, None))
    case("E の差だけが V/10 より小さい（P が 1 歩ごとに正と負）：行 3", {A: dict(spec=lambda s: s.update(P=[-.0077 / 360 if i % 2 else .01 / 360 for i in range(M)], phi=[.0023 / M] * M))}, lambda r, k: fu(r[A]) == ("試しにならない", 3, "判定不能") and r[A]["wake"] == ["E の最大と最小の差 < V/10"] and k["word"] == "判定不能")
    case("ΣK_n が V/10000 を超える：行 4", {A: dict(spec=tasu(n_pts=10 ** 8))}, is_(("読めない", 4, "判定不能"), "判定不能"))
    # --- ③ 後の歩の正の仕事
    s1 = dict(phi={9: 3e-5}, seam={9: 1.5e-5}); ookii = lambda s: (tasu(**s1)(s), s.update(P=s["P"][:360] + [p * 3 if p > 0 else p for p in s["P"][360:]]))
    case("③歩 10 で V_10/1000 < Σr < V/1000：線 2・4 の外", {A: dict(spec=tasu(**s1))}, lambda r, k: soto(r[A]) == ["2", "4"] and r[A]["retsu"]["r_wa"][9] < r[A]["ryou"]["V"] / 1000 and r[A]["lines"]["2"]["soto_hajime"] == 10)
    mae = last["q"]["runs"][A]
    case("③後の歩の正の仕事を 3 倍にしても、前の歩の V_k・線 2〜4 は動かない", {A: dict(spec=ookii)}, lambda r, k: r[A]["ryou"]["V"] > 1.2 * mae["ryou"]["V"] and all(r[A]["retsu"][c][:360] == mae["retsu"][c][:360] for c in ("V_k", "r_wa", "s_sei_wa")) and soto(r[A]) == ["2", "4"] and r[A]["lines"]["2"]["soto_hajime"] == 10)
    # --- 別の組み方（有理数。表の 2 節の字から）と、乱れた入力
    rng = random.Random(980); mid = {}
    def midare(s):
        for i in range(M):
            s["L1"][i] = s["L0"][i] + rng.uniform(-1, 1) * 1e-4; s["seam"][i] = rng.uniform(-1, 1) * 2e-8; s["amari"][i] = rng.uniform(-1, 1) * 1e-12; s["phi"][i] *= rng.uniform(.5, 1.5)
            if i + 1 < M: s["L0"][i + 1] = s["L1"][i] + rng.uniform(-1, 1) * 1e-7
        mid["s"] = s
    def terasu(r, k):
        q = rows_of(A, mid["s"], meta); S = [x["rec"] for x in q[3:3 + M]]; F = Fr; g = F(G); Ep = [F(x["E_step"]["before"]) for x in S] + [F(q[-1]["E_next"][0])]; Lp = [F(x["kn"]["L0"]) for x in S] + [F(S[-1]["kn"]["L1"])]
        V = Ep[0] + g * (Lp[0] - 2 * F(math.sqrt(math.pi * AREA))); sr = sp = F(0); W = {x: [] for x in ("1", "1a", "2", "3", "4")}
        for n, x in enumerate(S):
            y, e, P, Phi = x["kn"], x["E_step"], F(x["work"]), F(x["E_step"]["visc"]); En, Lm = F(e["after"]), F(y["L1"])
            K = (abs(Ep[n]) + abs(En) + g * Lp[n] + g * Lm + abs(P) + Phi) * (y["n_pts"] + 2 * y["n_curve"]) / 2 ** 53 + abs(2 * F(y["work_s"])) + abs(F(y["work_e"])) + abs(g * F(y["mu"]) * F(y["dA"]))
            z = Ep[n + 1] - Ep[n] - P + g * (Lp[n + 1] - Lp[n]) + Phi; s = (Ep[n + 1] - En) + g * (Lp[n + 1] - Lm); V += max(P, 0); sr += z; sp += max(s, 0)
            for c, val in (("1", z - Phi - K), ("1a", En - Ep[n] + g * (Lm - Lp[n]) - P + Phi - K), ("2", sr - V / 1000), ("3", -V / 100 - sr), ("4", sp - V / 1000)): W[c].append(val)
        mid["sa"] = {c: abs(float(max(v)) - r[A]["lines"][c]["worst"]) for c, v in W.items()}
        return all(v < 1e-16 for v in mid["sa"].values()) and soto(r[A]) == sorted(c for c, v in W.items() if max(v) > 0) and "1a" in soto(r[A])
    case("乱れた入力：線の値と内外が、有理数で組んだ別の式と合う", {A: dict(spec=midare)}, terasu); print("   差の最大", mid.get("sa"))

    # --- 頭の ten・hyou（一番先）
    died = lambda q: q[:40] + [dict(died=38, why="RuntimeError: x")]; nan = rec(7, lambda r: r["kn"].update(L1=NAN)); kowa = lambda q: q + ['{"rec": {"k": 7']; sen1 = tasu(phi={9: 0.0}, seam={9: 1e-9})
    for t, w in (("64", 64), ("字の 256", "256"), ("null", None), ("真偽", True)): case(f"ten が {t}：INVALID", {A: dict(head=dict(ten=w))}, is_(INV, "判定不能", "頭の ten"))
    for t, w in (("でたらめ", "0" * 64), ("a〜c の表", "5079d2778f08b3798aebed0543a518ef2d6b65ffd4033310509ee12358ad7270")): case(f"hyou が{t}：INVALID", {A: dict(head=dict(hyou=w))}, is_(INV, "判定不能", "頭の hyou"))
    for w in ("ten", "hyou"): case(f"{w} の欄が無い ＋ died：INVALID が先（P 統括の 2）", {A: dict(nuku=[w], rows=died)}, is_(INV, "判定不能", f"頭の {w} が無い", "止まった（died）"))
    case("ten 違い ＋ died：INVALID が先で、died は並べる", {A: dict(head=dict(ten=64), rows=died)}, is_(INV, "判定不能", "止まった（died）"))
    case("hyou 違い ＋ 有限でない数：INVALID が先", {A: dict(head=dict(hyou="x"), rows=nan)}, is_(INV, "判定不能", "有限でない数"))
    case("ten 違い ＋ もう 1 本が died：組は未達", {A: dict(head=dict(ten=64)), B: dict(rows=died)}, lambda r, k: fu(r[A]) == INV and fu(r[B]) == F2 and k["word"] == "未達")
    case("ten 違い ＋ 同じ走りの muL 違い：組は判定不能（設定違いで語を止めない）", {A: dict(head=dict(ten=64, muL=.02))}, is_(INV, "判定不能", "頭の muL"))
    case("ten 違い ＋ 線 1 の外：INVALID、外れは並べる", {A: dict(head=dict(ten=64), spec=sen1)}, is_(INV, "判定不能", "線 1 の外"))
    # --- died
    case("died：FAIL（行 2）、歩を名指す", {A: dict(rows=died)}, lambda r, k: is_(F2, "未達", "止まった", "外れは無い")(r, k) and r[A]["tomatta"]["k"] == 38 and r[A]["lines"] is None)
    case("died ＋ 止まる前の線 1 の外：FAIL、外れを並べる", {A: dict(rows=died, spec=sen1)}, is_(F2, "未達", "読めた 36 歩の線：線 1 の外：歩 10 から 1 歩"))
    case("died ＋ 壊れた行：FAIL", {A: dict(rows=lambda q: kowa(died(q)))}, is_(F2, "未達", "壊れた行"))
    case("died の行が壊れている：FAIL", {A: dict(rows=lambda q: q[:40] + ['{"died": 38, "why": "Run'])}, is_(F2, "未達", "止まった"))
    for t in ('"died": 38, "why": "Run"}', 'died": 38, "wh', 'ied": 38, "why": "Run"}'): case(f"died の行の前が欠けた切れ端 {t}：FAIL", {A: dict(rows=lambda q: q[:40] + [t])}, is_(F2, "未達", "止まった"))
    case("died ＋ 欄の欠け ＋ 頭の欄の欠け：FAIL", {A: dict(nuku=["muL"], rows=lambda q: rec(9, lambda r: r["kn"].pop("mu"))(died(q)))}, is_(F2, "未達", "頭の muL が無い", "欄の欠け kn.mu"))
    case("died ＋ head の行が無い：INVALID が先（ten・hyou が無い）、died を並べる", {A: dict(rows=lambda q: died(q)[1:])}, is_(INV, "判定不能", "止まった", "head が無い"))
    case("died ＋ head の行が壊れているが、ten・hyou の字は表と同じ：FAIL", {A: dict(rows=lambda q: [json.dumps(q[0])[:-3]] + died(q)[1:])}, is_(F2, "未達", "壊れた行 1"))
    case("died ＋ 頭の設定の違い：走りは FAIL、組の語は付けない", {A: dict(head=dict(muL=.02), rows=died)}, lambda r, k: is_(F2, None, "頭の muL")(r, k) and f"設定の違う走りの FAIL：{A}" in k["note"])
    case("died と、もう 1 本の切れ：未達", {A: dict(rows=died), B: dict(rows=lambda q: q[:100])}, lambda r, k: fu(r[A]) == F2 and fu(r[B]) == NR and k["word"] == "未達")
    # --- 有限でない数
    for t, fn in (("kn.L1 が NaN", nan), ("work が NaN", rec(7, lambda r: r.update(work=NAN))), ("E_step.visc が inf", rec(3, lambda r: r["E_step"].update(visc=INF))), ("dsurf が -inf", rec(3, lambda r: r.update(dsurf=-INF))),
                  ("kn.n_pts が桁あふれ", rec(3, lambda r: r["kn"].update(n_pts=10 ** 400))), ("記録 0 の area が NaN", rec(0, lambda r: r.update(area=NAN))), ("歩の後の area が NaN", rec(3, lambda r: r.update(area=NAN))), ("E_next[0] が NaN", lambda q: q[:-1] + [dict(done=True, E_next=[NAN, 0.0])]),
                  *((f"stop.{w} が NaN", rec(3, lambda r, w=w: r["stop"].update({w: NAN}))) for w in ("curve", "solve", "theta", "map"))):
        case(f"線に使う欄・stop・area：{t}：FAIL", {A: dict(rows=fn)}, is_(F2, "未達", "有限でない数"))
    case("有限でない数 ＋ 壊れた行：FAIL", {A: dict(rows=lambda q: kowa(nan(q)))}, is_(F2, "未達"))
    case("有限でない数 ＋ 欄の欠け：FAIL", {A: dict(rows=lambda q: rec(9, lambda r: r["kn"].pop("mu"))(nan(q)))}, is_(F2, "未達", "欄の欠け kn.mu"))
    case("有限でない数 ＋ 余り ＋ 頭の欄の欠け：FAIL", {A: dict(nuku=["force"], rows=lambda q: nan(q) + [dict(done=True, E_next=[1.0, 0.0])])}, is_(F2, "未達", "余り", "頭の force が無い"))
    case("有限でない数 ＋ 切れ（done 無し）：FAIL", {A: dict(rows=lambda q: nan(q)[:100])}, is_(F2, "未達"))
    case("壊れた行の中の、線に使う欄の NaN：FAIL", {A: dict(rows=lambda q: q[:50] + [json.dumps(dict(rec=dict(q[50]["rec"], work=NAN)))[:-4]] + q[51:])}, is_(F2, "未達", "の work"))
    case("壊れた done の行の中の E_next が NaN：FAIL", {A: dict(rows=lambda q: q[:-1] + ['{"done": true, "E_next": [NaN, 0'])}, is_(F2, "未達", "E_next"))
    for t in ("u_rho", "umax_L", "umax_H", "E", "kin_U", "kn.dual_s", "kn.dual_e", "kn.drop"):
        w = t.split("."); fn = rec(3, lambda r: (r["kn"] if len(w) > 1 else r).update({w[-1]: NAN}))
        case(f"記録だけの欄の NaN（{t}）、done：INVALID", {A: dict(rows=fn)}, is_(INV, "判定不能", "記録だけの欄"))
    case("記録だけの欄の NaN、done 無し：NOT RUN で並べる", {A: dict(rows=lambda q: rec(3, lambda r: r.update(u_rho=NAN))(q)[:100])}, is_(NR, "判定不能", "記録だけの欄"))
    case("比の欄の inf：並べるだけ", {A: dict(rows=rec(3, lambda r: r.update(o_dev=INF)))}, is_(PASS, None, "o_dev"))
    # --- 切れ
    case("切れ（done も died も無い）：NOT RUN", {A: dict(rows=lambda q: q[:100])}, is_(NR, "判定不能", "最後の記録は k = 97"))
    case("切れ ＋ 線 1a・1 の外：NOT RUN、外れを並べる", {A: dict(spec=tasu(phi={9: 0.0}, seam={9: 1e-9}, amari={96: 1e-9}), rows=lambda q: q[:100])}, is_(NR, "判定不能", "線 1 の外：歩 10", "線 1a の外：歩 97"))
    case("切れ ＋ 最後の行が書きかけ：NOT RUN", {A: dict(rows=lambda q: q[:100] + ['{"rec": {"k": 98, "E'])}, is_(NR, "判定不能", "壊れた行"))
    case("paused で終わり：NOT RUN", {A: dict(rows=lambda q: q[:100] + [dict(paused=97, E_next=[1.0, 0.0])])}, is_(NR, "判定不能", "paused"))
    case("paused と resumed を挟んで done：PASS（余りに数えない）", {A: dict(rows=lambda q: q[:100] + [dict(paused=97, E_next=[1.0, 0.0]), dict(resumed=97)] + q[100:])}, is_(PASS, None))
    karappo = lambda d: (open(d + "/log", "w").close(), lambda: None)[1]
    def nakusu(d): os.remove(d + "/log"); return lambda: None
    case("log が空、もう 1 本は PASS：判定不能", {A: dict(after=karappo)}, is_(NR, "判定不能", "log が空"))
    case("log が空、相手も空：判定不能", {A: dict(after=karappo), B: dict(after=karappo)}, is_(NR, "判定不能"))
    case("log が空、相手は無い：判定不能", {A: dict(after=karappo), B: dict(after=nakusu)}, is_(NR, "判定不能"))
    # --- done で欠け・食い違い
    def kesu(f):
        def g(d): os.rename(f"{d}/{f}", f"{d}/{f}.aside"); return lambda: os.rename(f"{d}/{f}.aside", f"{d}/{f}")
        return g
    for t, fn in (("歩の欠け", lambda q: q[:50] + q[51:]), ("最後の歩の欠け", lambda q: q[:-2] + q[-1:]), ("欄の欠け（kn.work_s）", rec(7, lambda r: r["kn"].pop("work_s"))), ("欄が null", rec(7, lambda r: r.update(work=None))), ("欄が字", rec(7, lambda r: r.update(work="1"))),
                  ("記録だけの欄の欠け（kn.dual_s）", rec(7, lambda r: r["kn"].pop("dual_s"))), ("stop.curve の欠け", rec(7, lambda r: r["stop"].pop("curve"))), ("記録の cells の欠け", rec(7, lambda r: r.pop("cells"))), ("E_next の欠け", lambda q: q[:-1] + [dict(done=True)]), ("壊れた行", kowa), ("head が無い", lambda q: q[1:]), ("lines の行が無い", lambda q: q[:1] + q[2:]),
                  ("done の行が壊れている", lambda q: q[:-1] + ['{"done": true, "secs": 1']), ('{"rec": null} の行', lambda q: q[:50] + [dict(rec=None)] + q[50:]), ("知らない行", lambda q: q[:50] + [dict(x=1)] + q[50:])):
        case(f"done で{t}：INVALID", {A: dict(rows=fn)}, is_(INV, "判定不能"))
    for w in ("muL", "force", "kazu", "sha256", "start_sha256", "N"): case(f"頭の欄 {w} が無い：欠け（INVALID）で、設定の違いに数えない", {A: dict(nuku=[w])}, lambda r, k: is_(INV, "判定不能", f"頭の {w}")(r, k) and r[A]["chigau"] == [])
    case("kn.sg が 1 歩だけ違う：食い違い（INVALID）", {A: dict(rows=rec(5, lambda r: r["kn"].update(sg=.2)))}, lambda r, k: is_(INV, "判定不能", "kn.sg")(r, k) and r[A]["chigau"] == [])
    HD = 1e-12 * G * 2 * LEN      # 食い違いの幅（3.2e-13）
    for t, x in (("足す", 1.05), ("引く", -1.05)): case(f"dsurf が γ(L1−L0) と幅の 1.05 倍違う（{t}）：食い違い（INVALID）", {A: dict(rows=rec(5, lambda r: r.update(dsurf=r["dsurf"] + x * HD)))}, is_(INV, "判定不能", "dsurf と"))
    for t, x in (("−", -.95), ("＋", .95)): case(f"dsurf の差が幅の {t}.95 倍（内）：食い違いに数えず、d_n にも入らない", {A: dict(rows=rec(5, lambda r: r.update(dsurf=r["dsurf"] + x * HD)))}, lambda r, k: fu(r[A]) == PASS and "dsurf と" not in str(r[A]["wake"] + r[A]["naraberu"]) and r[A]["ryou"]["ryouhen"]["au"] and abs(r[A]["retsu"]["d"][4]) < 1e-16 + 1e-17 * 2)
    case("kn.sg が 1 ulp だけ違う：食い違い（INVALID）", {A: dict(rows=rec(5, lambda r: r["kn"].update(sg=math.nextafter(G, 1))))}, is_(INV, "判定不能", "kn.sg"))
    # --- 有限の値のあふれ（発散）
    big = lambda k: rec(k, lambda r: (r["E_step"].update(before=1e308, after=-1e308), r.update(work=1.5e308)))
    big2 = lambda q: rec(8, lambda r: r.update(work=1.5e308))(rec(7, lambda r: r.update(work=1.5e308))(q))
    case("あふれ、記録はそろう：FAIL（行 2、発散）", {A: dict(rows=big(7))}, is_(F2, "未達", "発散"))
    case("あふれ ＋ 切れ：FAIL", {A: dict(rows=lambda q: big(7)(q)[:100])}, is_(F2, "未達", "発散", "NOT RUN に当たる訳"))
    case("あふれ ＋ 切れ（和だけがあふれる：正の仕事の 2 歩）：FAIL", {A: dict(rows=lambda q: big2(q)[:100])}, is_(F2, "未達", "発散"))
    case("あふれ ＋ 歩の欠け（欠けの後の歩であふれる）：FAIL", {A: dict(rows=lambda q: big2(q)[:5] + big2(q)[6:])}, is_(F2, "未達", "発散", "INVALID に当たる訳"))
    case("あふれ ＋ deguchi.json の欠け：FAIL", {A: dict(rows=big(7), after=kesu("deguchi.json"))}, is_(F2, "未達", "発散"))
    case("あふれ ＋ ten 違い ＋ 切れ：INVALID が先で、発散を並べる", {A: dict(head=dict(ten=64), rows=lambda q: big(7)(q)[:100])}, is_(INV, "判定不能", "発散"))
    case("n_pts が大きすぎる整数で切れ：FAIL", {A: dict(rows=lambda q: rec(7, lambda r: r["kn"].update(n_pts=10 ** 308, n_curve=10 ** 308))(q)[:100])}, is_(F2, "未達", "発散"))
    # --- lines の行の非有限、切れた died
    lnan = lambda s: (lambda q: q[:1] + [s] + q[2:])
    case("lines の行の中の NaN：FAIL にしない（PASS）", {A: dict(rows=lnan(dict(lines=dict(curve=NAN, solve=INF, theta=NAN, map=1.0), CQ=.01)))}, is_(PASS, None))
    for t in ('{"lines": {"curve": NaN, "theta": NaN', 'ves": {"curve": NaN, "map": NaN}, "CQ": .01'): case(f"壊れた lines の行の中の NaN {t}：INVALID", {A: dict(rows=lnan(t))}, is_(INV, "判定不能", "壊れた行 2"))
    case("壊れた歩の記録の中の stop.theta の NaN：FAIL", {A: dict(rows=lambda q: q[:50] + ['{"rec": {"k": 48, "stop": {"theta": NaN, "ma'] + q[51:])}, is_(F2, "未達", "の theta"))
    for t in ('{"died"', '{"died', 'died"'): case(f"{t} で切れた行：FAIL", {A: dict(rows=lambda q: q[:40] + [t])}, is_(F2, "未達", "止まった"))
    case("記録の歩が欠けた所の前後の線の外れを並べる：INVALID", {A: dict(spec=tasu(phi={9: 0.0, 99: 0.0}, seam={9: 1e-9, 99: 1e-9}), rows=lambda q: q[:50] + q[51:])}, is_(INV, "判定不能", "線 1 の外：歩 10 から 2 歩"))
    for f in ("s_200.npz", "st_720.npz", "deguchi.json"): case(f"done で {f} の欠け：INVALID。線の値は並べる", {A: dict(after=kesu(f))}, lambda r, k: is_(INV, "判定不能", "記録から組んだ線は「PASS」")(r, k) and soto(r[A]) == [])
    case("deguchi.json の欠け ＋ 線 1 の外：INVALID のまま、外れを隠さない", {A: dict(spec=sen1, after=kesu("deguchi.json"))}, is_(INV, "判定不能", "「FAIL」", "線 1 の外"))
    def mon(fn, awase):
        """gate.jsonl の行を直す。awase：deguchi.json の SHA-256 も合わせる"""
        def g(d):
            with open(d + "/gate.jsonl") as f: L = f.readlines()
            with open(d + "/gate.jsonl", "w") as f: f.writelines(fn(L))
            if awase:
                with open(d + "/deguchi.json") as f: q = json.load(f)
                with open(d + "/deguchi.json", "w") as f: json.dump(dict(q, gate_sha256=sha(d + "/gate.jsonl")), f)
            return lambda: None
        return g
    case("gate.jsonl の SHA-256 が deguchi.json と違う：INVALID", {A: dict(after=mon(lambda L: L + ["\n"], False))}, is_(INV, "判定不能", "gate_sha256"))
    case("gate.jsonl の歩の欠け：INVALID", {A: dict(after=mon(lambda L: L[:30] + L[31:], True))}, is_(INV, "判定不能", "gate.jsonl の歩"))
    case("gate.jsonl の壊れた行：INVALID", {A: dict(after=mon(lambda L: L[:-1] + ['{"k": 72'], True))}, is_(INV, "判定不能", "gate.jsonl"))
    # --- 状態の中
    def jt(k, f=None, **kw):
        def g(d):
            f(d) if f else jou(d, k, **kw)
            return lambda: jou(d, k)
        return g
    case("状態の cells が記録と違う：INVALID", {A: dict(after=jt(300, cells=(1, 0)))}, is_(INV, "判定不能", "記録 300 の cells"))
    case("状態の曲線が記録の area と違う（半径 1e-6 倍）：INVALID", {A: dict(after=jt(300, c=.5 + .5j + (C1 - .5 - .5j) * (1 + 1e-6)))}, is_(INV, "判定不能", "記録 300 の area"))
    case("状態の曲線のずれが 1e-9 の内：PASS", {A: dict(after=jt(300, c=.5 + .5j + (C1 - .5 - .5j) * (1 + 1e-10)))}, is_(PASS, None))
    case("始めの曲線が頭の start_sha256 と違う：INVALID", {A: dict(after=jt(0, c=C1 * (1 + 1e-15)))}, is_(INV, "判定不能", "start_sha256"))
    case("状態の c1 に NaN：INVALID", {A: dict(after=jt(300, c=np.where(np.arange(24) == 3, NAN, C1)))}, is_(INV, "判定不能", "壊れた状態"))
    case("状態の点の数が違う：INVALID", {A: dict(after=jt(300, c=C1[:16]))}, is_(INV, "判定不能", "壊れた状態"))
    def tsubusu(p):
        def f(d):
            with open(f"{d}/{p}", "wb") as h: h.write(b"PK")
        return f
    for p in ("s_300.npz", "st_300.npz"): case(f"{p} が壊れている：INVALID", {A: dict(after=jt(300, f=tsubusu(p)))}, is_(INV, "判定不能", "壊れた状態"))
    case("箱のずらし（cells）が記録と状態でそろう：PASS で、数える", {A: dict(rows=rec(300, lambda r: r.update(cells=[1, 0])), after=jt(300, cells=(1, 0)))}, lambda r, k: fu(r[A]) == PASS and r[A]["ryou"]["cells"]["zero_de_nai_kazu"] == 1 and r[A]["ryou"]["cells"]["hajime"] == 300)
    # --- 余り
    nobasu = lambda q: q[:-1] + [dict(rec=dict(q[-2]["rec"], k=M + 1, E_step=dict(before=5.0, after=5.0, visc=0.0)))] + q[-1:]
    case("余り：721 歩目の記録：INVALID。その値を線に使わない", {A: dict(rows=nobasu)}, lambda r, k: is_(INV, "判定不能", "より後の記録 1 個", "「PASS」")(r, k) and soto(r[A]) == [])
    for t, fn in (("同じ中身の歩が 2 度", lambda q: q[:50] + [q[50]] + q[50:]), ("中身の違う同じ歩が 2 つ", lambda q: q[:50] + [dict(rec=dict(q[50]["rec"], work=1.0))] + q[50:]), ("done の後の行", lambda q: q + [q[1]]), ("done が 2 つ", lambda q: q + [q[-1]]), ("head が 2 つ", lambda q: q[:1] + q), ("逆順", lambda q: q[:2] + [q[3], q[2]] + q[4:])):
        case(f"余り：{t}：INVALID", {A: dict(rows=fn)}, is_(INV, "判定不能", "余り"))
    case("余り ＋ died：FAIL が先", {A: dict(rows=lambda q: q[:1] + died(q))}, is_(F2, "未達", "余り"))
    # --- 頭のほかの設定
    for kw in (dict(muL=.02), dict(force=False), dict(M=320), dict(N=24), dict(name=B), dict(kn=False), dict(NTH=1536), dict(sha256={"kotei980.json": "0" * 64}), dict(rL=1.0), dict(center=[.51, .5]), dict(tau="x"), dict(kazu=dict(file="x"))):
        case(f"頭の {next(iter(kw))} が違う：並べて、走りにも組にも語を付けない", {A: dict(head=kw)}, is_(AT, None, "頭の " + next(iter(kw))))
    chi = dict(head=dict(muL=.02))
    case("設定の違い ＋ 正しい設定のもう 1 本が died：未達（P 統括の 1）", {A: chi, B: dict(rows=died)}, lambda r, k: fu(r[A]) == AT and k["word"] == "未達" and "頭の muL" in k["note"])
    case("設定の違い ＋ 正しい設定のもう 1 本が線 1 の外：未達", {A: chi, B: dict(spec=sen1)}, lambda r, k: fu(r[A]) == AT and fu(r[B]) == F5 and k["word"] == "未達")
    case("設定の違い ＋ もう 1 本が INVALID：組の語は付けない", {A: chi, B: dict(rows=kowa)}, lambda r, k: fu(r[B]) == INV and k["word"] is None)
    case("設定の違う走りだけが線 1 の外：組の語は付けず、FAIL を書く", {A: dict(chi, spec=sen1)}, lambda r, k: is_(AT, None, "表の数で組めば「FAIL」")(r, k) and f"設定の違う走りの FAIL：{A}" in k["note"])
    # --- 組の順
    case("判定不能 と PASS：判定不能", {A: dict(spec=tasu(n_pts=10 ** 8))}, lambda r, k: fu(r[B]) == PASS and k["word"] == "判定不能")
    case("FAIL と 判定不能：未達", {A: dict(spec=tasu(n_pts=10 ** 8)), B: dict(spec=tasu(phi={9: 0.0}, seam={9: 1e-9}))}, lambda r, k: fu(r[A])[1] == 4 and fu(r[B]) == F5 and k["word"] == "未達")
    print(f"{sum(done)}/{len(done)} 期待どおり")
    if not keep: shutil.rmtree(tmp)
    return 0 if all(done) else 1


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if not v.startswith("--")]
    if len(a) != 3: raise SystemExit("使い方：tameshi_md_a.py <一時の場所> <Y の kotei980.json> <表> [--nokosu]")
    sys.exit(main(os.path.abspath(a[0]), os.path.abspath(a[1]), os.path.abspath(a[2]), "--nokosu" in sys.argv, next((v[7:] for v in sys.argv if v.startswith("--dake=")), None)))
