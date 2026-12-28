"""yomi_a_dan2.py（M4 の流し直しの段 2、格子 36）を、作った入力と偽の門で確かめる。
tameshi_a_dan2.py <一時の場所（無いこと）> <kotei980.json> <表 980_LINES_M4_256.md> [--nokosu]
一時の場所に木を作り、yomi_a_dan2.py の写しと偽の tools/ops/open_gate.py を置く。偽の門が使われる事を先に確かめ、外れたら何も試さない。
実の走りは読まない。偽の置き場は MA 6 本と MC 2 本（720 歩。全部の状態のファイルが在り、gate.jsonl は歩 1・10・20…720）。"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"): os.environ[_v] = "1"
import copy, hashlib, json, math, shutil, subprocess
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
VER, GROUP = "cda161667c80a5208f7cf85c57c653155624541b", "980-M4abc-256-dan2"
NAMES = ["MA_h_36_2", "MA_l_36_1", "MA_h_36_1", "MA_l_36_2", "MA_l_36_3", "MA_h_36_3", "MC_l_36_1", "MC_h_36_1"]
A, B, C = "MA_l_36_1", "MC_h_36_1", "MC_l_36_1"
M, TAU, GAMMA, R, NC = 720, 1.0 / 720, 0.1, 0.26, 16
DELTA, E0, LEN = 0.001 / 720, 0.002, 1.6
AREA_M = ((LEN - 0.01) / 2) ** 2 / math.pi      # gamma (L - 2 sqrt(pi A)) = .001、V = .003
NAN = float("nan")


def sha(f):
    with open(f, "rb") as h: return hashlib.sha256(h.read()).hexdigest()


def spec_base():
    return dict(phi=[DELTA] * M, d=[0.0] * M, seam=[0.0] * M, u=[0.01] * (M + 1), n_pts=1000, L0=[LEN] * M, L1=[LEN] * M)


def write_run(dan1, name, sp, meta, head_edit=None, rows_edit=None):
    d = os.path.join(dan1, name); os.makedirs(d, exist_ok=True)
    drop = name.split("_")[1]
    mo, mk = (0.01, 1e-4) if name[:2] == "MC" else (0.01, 0.01)
    muL, muH = (mk, mo) if drop == "l" else (mo, mk)
    c = np.exp(2j * np.pi * np.arange(NC) / NC) * R + 0.5 + 0.5j
    for k in range(M + 1):
        if not os.path.exists(f"{d}/s_{k:03d}.npz"):
            np.savez(f"{d}/s_{k:03d}.npz", c1=c, y1=np.zeros(1), cells=np.zeros(2, int))
            if k: np.savez(f"{d}/st_{k:03d}.npz", cm=c, ym=np.zeros(1))
    head = dict(name=name, hyou=meta["hyou"], ten=256, kn=True, N=36, M=M, tau=TAU, SGM=GAMMA, R=R, rL=0.001 if drop == "l" else 1.0,
                rH=1.0 if drop == "l" else 0.001, muL=muL, muH=muH, start_sha256=hashlib.sha256(c.tobytes()).hexdigest(),
                sha256={"kotei980.json": meta["kotei"]})
    if head_edit: head.update(head_edit)
    rows = [dict(head=head), dict(lines=dict(curve=1.0, solve=1.0, theta=1.0, map=1.0), CQ=0.01)]
    E = E0
    rec = lambda k: dict(k=k, cells=[0, 0], u_rho=sp["u"][k], umax_L=0.02, umax_H=0.01, area=AREA_M, e_L=NAN)
    rows.append(dict(rec=rec(0)))
    for n in range(M):
        after = E + sp["d"][n] - sp["phi"][n]
        kn = dict(L0=sp["L0"][n], L1=sp["L1"][n], work_s=0.0, work_e=0.0, drop=0.0, mu=0.0, dA=0.0, dual_s=1e-18, dual_e=1e-18,
                  n_pts=sp["n_pts"], n_curve=800, sg=GAMMA)
        r = rec(n + 1); r.update(E_step=dict(before=E, after=after, visc=sp["phi"][n]), kn=kn, work=0.0, dsurf=GAMMA * (sp["L1"][n] - sp["L0"][n]),
                                 stop=dict(curve=1e-18, solve=1e-18, theta=1e-18, map=1e-18))
        rows.append(dict(rec=r)); E = after + sp["seam"][n]
    rows.append(dict(done=True, secs=1.0, cpu=1.0, peak_GB=0.5, E_next=[E, 0.0]))
    if rows_edit: rows = rows_edit(rows)
    with open(d + "/log", "w") as f: f.writelines((q if isinstance(q, str) else json.dumps(q)) + "\n" for q in rows)
    with open(d + "/gate.jsonl", "w") as f: f.writelines(json.dumps(dict(k=k)) + "\n" for k in [1, *range(10, M + 1, 10)])
    with open(d + "/deguchi.json", "w") as f: json.dump(dict(name=name, steps=M, log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl")), f)


def at(lst, i, v):
    lst[i] = v


def edit_rec(k, f):
    def g(rows):
        f(rows[2 + k]["rec"]); return rows
    return g


def died(rows):
    return rows[:40] + [dict(died=38, why="x")]


def main(tmp, kotei, table, keep):
    os.makedirs(tmp)          # 在れば止まる（他の物を消さないため）
    tool = tmp + "/tree/design/checks/980_yomi_a"; ops = tmp + "/tree/tools/ops"; dan1 = tmp + "/dan1"
    os.makedirs(tool); os.makedirs(ops)
    shutil.copy(HERE + "/yomi_a_dan2.py", tool + "/yomi_a_dan2.py")
    with open(ops + "/open_gate.py", "w") as f: f.write(FAKE)

    def allow(*g):
        with open(ops + "/allow.txt", "w") as f: f.write(" ".join(g))
    results = []

    def run(dan=None, tbl=None, kt=None):
        o = f"{tmp}/out.json"
        if os.path.exists(o): os.remove(o)
        p = subprocess.run([sys.executable, "-I", tool + "/yomi_a_dan2.py", dan or dan1, kt or kotei, tbl or table, o], capture_output=True, text=True)
        return p, (json.load(open(o)) if os.path.exists(o) else None)

    def check(label, cond, info=""):
        results.append(bool(cond)); print(("OK " if cond else "NG ") + label + ("" if cond else " : " + str(info)[:600]))

    def calls():
        return open(ops + "/calls.txt").read().splitlines() if os.path.exists(ops + "/calls.txt") else []

    # --- 偽の門が使われる事（走りの置き場が無いまま、全部断る） ---
    allow()
    p, q = run(dan=tmp + "/nai")
    check("偽の門が使われ、表の版と組の名で 1 回呼ばれ、断ると出力が無い",
          p.returncode == 1 and q is None and calls() == [f"FAKE {VER} {GROUP}"] and "FAKE-GATE" in p.stderr, (calls(), p.stderr))
    if not results[-1]: raise SystemExit("偽の門が使われていない：止める")
    allow("980-S-dan2", "980-M4abc-dan2", "980-M4abc-256-dan1")
    p, q = run(dan=tmp + "/nai")
    check("前の版の組の許しでは開かない", p.returncode == 1 and q is None and "FAKE-GATE" in p.stderr, p.stderr)
    allow(GROUP)

    meta = dict(hyou=sha(table), kotei=sha(kotei))
    base = {n: spec_base() for n in NAMES}
    for n in NAMES: write_run(dan1, n, base[n], meta)
    for n in ("S2_l_36_1", "MA_l_24_1", "MA_l_48_1"): os.makedirs(f"{dan1}/{n}"); os.mkfifo(f"{dan1}/{n}/log")      # 開けば止まらなくなる物

    p, q = run()
    r = q["runs"] if q else {}
    good = q and set(r) == set(NAMES) and set(q["sheets"]) == {"MA"} and all(x["complete"] and x["hyou_ok"] and "jigo" not in x for x in r.values())
    good = good and all(r[n]["lines"][k]["pass"] is True for n in r for k in ("1", "1a", "2", "3", "4"))
    s = q["sheets"]["MA"] if q else {}
    check("8 本とも内：S・段 1・段 3 は出ず、語はまだ出ない、事後の字は無い", good and s["word"] is None and s["row"] is None and s["note"].startswith("語はまだ出ない") and "事後" not in s["note"], p.stderr or q)

    p, q = run(tbl=kotei)
    check("渡した表の SHA-256 が違う：走りを読まずに止まる", p.returncode == 1 and q is None and "SHA-256" in p.stderr, p.stderr)
    bad = json.load(open(kotei)); bad["hyou"]["M4"]["v"] = "0" * 64
    with open(tmp + "/kotei_bad.json", "w") as f: json.dump(bad, f)
    p, q = run(kt=tmp + "/kotei_bad.json")
    check("kotei の hyou.M4 が違う：走りを読まずに止まる", p.returncode == 1 and q is None and "SHA-256" in p.stderr, p.stderr)

    def case(label, edits, expect):
        """edits：名 -> dict(spec=…, head_edit=…, rows_edit=…)。読んで、戻す。expect(runs, sheet) -> bool"""
        for n, kw in edits.items():
            kw = dict(kw); sp = copy.deepcopy(base[n]); kw.pop("spec", lambda s: None)(sp); write_run(dan1, n, sp, meta, **kw)
        p, q = run()
        check(label, q is not None and expect(q["runs"], q["sheets"]["MA"]), p.stderr or q)
        for n in edits: write_run(dan1, n, base[n], meta)

    failed = lambda x: sorted(k for k, v in x["lines"].items() if v["pass"] is False)
    no_lines = lambda x: not x["complete"] and all(v["pass"] is None for v in x["lines"].values())
    word = lambda s, w, row: s["word"] == w and s["row"] == row
    out = lambda lines: (lambda r, s: r[A]["complete"] and failed(r[A]) == lines and word(s, "未達", 5))
    held = lambda why: (lambda r, s: no_lines(r[A]) and word(s, None, None) and s["note"].startswith("complete でない走りが在るので語を出さない") and f"{A}（{why}" in s["note"] and "事後" not in s["note"])

    # --- 線の内と外 ---
    case("線 1 だけ外", {A: dict(spec=lambda s: (at(s["phi"], 9, 0.0), at(s["seam"], 9, 1e-9)))}, out(["1"]))
    case("線 1a だけ外", {A: dict(spec=lambda s: (at(s["d"], 9, DELTA / 2), at(s["seam"], 9, -DELTA / 2)))}, out(["1a"]))
    case("線 2 と 4 が外", {A: dict(spec=lambda s: (at(s["phi"], 9, 5e-6), at(s["seam"], 9, 5e-6)))}, out(["2", "4"]))
    case("線 3 だけ外", {A: dict(spec=lambda s: (at(s["phi"], 9, 0.0), at(s["seam"], 9, -5e-5)))}, out(["3"]))
    case("線 4 だけ外", {A: dict(spec=lambda s: (at(s["phi"], 9, 0.0), at(s["seam"], 9, -5e-6), at(s["phi"], 19, 5e-6), at(s["seam"], 19, 5e-6)))}, out(["4"]))
    case("散逸が小さい：行 3 判定不能", {A: dict(spec=lambda s: s.update(phi=[DELTA / 100] * M))}, lambda r, s: word(s, "判定不能", 3))
    case("許しが線に近い：行 4 判定不能", {A: dict(spec=lambda s: s.update(n_pts=10 ** 9))}, lambda r, s: word(s, "判定不能", 4))

    case("MC（c）の線 1 だけ外：未達", {C: dict(spec=lambda s: (at(s["phi"], 9, 0.0), at(s["seam"], 9, 1e-9)))}, lambda r, s: r[C]["complete"] and failed(r[C]) == ["1"] and word(s, "未達", 5))
    case("MC（c）の頭の粘性が a の物：読めない、語は出さない", {C: dict(head_edit=dict(muL=0.01, muH=0.01))}, lambda r, s: no_lines(r[C]) and word(s, None, None) and f"{C}（head の mu" in s["note"])
    case("MC（c）の ten が 64：INVALID", {C: dict(head_edit=dict(ten=64))}, lambda r, s: no_lines(r[C]) and word(s, None, None) and f"{C}（INVALID：ten" in s["note"])
    case("格子 24 の歩の数の頭：読めない", {A: dict(head_edit=dict(N=24, M=320))}, held("head の格子か歩の数"))

    # --- ten と hyou ---
    for label, v in (("64", 64), ("512", 512), ("字の 256", "256"), ("無し", None)):
        case(f"ten が {label}：INVALID、語は出さない", {A: dict(head_edit=dict(ten=v))},
             lambda r, s: held("INVALID：ten")(r, s) and r[A]["hyou_ok"] and r[B]["complete"])
    for label, v in (("でたらめ", "0" * 64), ("前の表の物", "2d697b279ba850b55f1500a20d49d2da3d5614306db6a88e767c0bfa75cbfaa7")):
        case(f"hyou が{label}：INVALID", {A: dict(head_edit=dict(hyou=v))}, lambda r, s: held("INVALID：hyou")(r, s) and not r[A]["hyou_ok"])
    case("ten 違い ＋ died：INVALID が先", {A: dict(head_edit=dict(ten=64), rows_edit=died)}, held("INVALID：ten"))
    case("hyou 違い ＋ died：INVALID が先", {A: dict(head_edit=dict(hyou="0" * 64), rows_edit=died)}, held("INVALID：hyou"))
    case("ten 違い ＋ NaN：INVALID が先", {A: dict(head_edit=dict(ten=64), rows_edit=edit_rec(3, lambda r: r["E_step"].update(visc=NAN)))}, held("INVALID：ten"))
    case("INVALID ともう 1 本の線の外れ：語は出さない（元の版のまま）", {A: dict(head_edit=dict(ten=64)), B: dict(spec=lambda s: (at(s["phi"], 9, 0.0), at(s["seam"], 9, 1e-9)))},
         lambda r, s: held("INVALID：ten")(r, s) and failed(r[B]) == ["1"])

    # --- died と有限でない数（元の版のまま：名指して語を出さない） ---
    case("died：名指して語を出さない", {A: dict(rows_edit=died)}, held("途中で止まった（died）"))
    case("died ＋ 壊れた行：壊れた行が先（元の版のまま）", {A: dict(rows_edit=lambda rows: died(rows) + ['{"rec": '])}, held("log に読めない行"))
    case("died ＋ もう 1 本が INVALID：語は出さない", {A: dict(rows_edit=died), B: dict(head_edit=dict(ten=64))}, lambda r, s: held("途中で止まった（died）")(r, s) and f"{B}（INVALID：ten" in s["note"])
    for label, fn in (("E_step.visc が inf", edit_rec(3, lambda r: r["E_step"].update(visc=float("inf")))),
                      ("kn.L1 が NaN", edit_rec(7, lambda r: r["kn"].update(L1=NAN))),
                      ("work が NaN", edit_rec(7, lambda r: r.update(work=NAN))),
                      ("記録 0 の area が NaN", edit_rec(0, lambda r: r.update(area=NAN)))):
        case(f"使う欄：{label}：名指して語を出さない", {A: dict(rows_edit=fn)}, held("有限の数でない欄"))
    for label, fn in (("u_rho が NaN", edit_rec(3, lambda r: r.update(u_rho=NAN))),
                      ("dual_s が NaN", edit_rec(3, lambda r: r["kn"].update(dual_s=NAN)))):
        case(f"{label}：名指して語を出さない", {A: dict(rows_edit=fn)}, held("有限の数でない欄"))

    # --- 記録の欠け ---
    for label, fn in (("歩の欠け", lambda rows: rows[:50] + rows[51:]),
                      ("欄の欠け（dual_s）", edit_rec(7, lambda r: r["kn"].pop("dual_s"))),
                      ("終わりの行が無い", lambda rows: rows[:-1]),
                      ("壊れた行", lambda rows: rows + ["{"]),
                      ("head が無い", lambda rows: rows[1:])):
        case(f"{label}：名指して語を出さない", {A: dict(rows_edit=fn)}, held(""))
    case("head の物性が違う：名指して語を出さない", {A: dict(head_edit=dict(muL=0.02))}, held("head の muL"))

    for label, path in (("状態のファイルの欠け", "s_200.npz"), ("deguchi.json の欠け", "deguchi.json"), ("log の欠け（NOT RUN）", "log")):
        full = f"{dan1}/{B}/{path}"; os.rename(full, full + ".aside")
        p, q = run()
        check(f"{label}：名指して語を出さない", q and no_lines(q["runs"][B]) and word(q["sheets"]["MA"], None, None) and f"{B}（" in q["sheets"]["MA"]["note"], p.stderr or q)
        os.rename(full + ".aside", full)

    print(f"{sum(results)}/{len(results)} 期待どおり")
    if not keep: shutil.rmtree(tmp)
    return 0 if all(results) else 1


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if v != "--nokosu"]
    if len(a) != 3: raise SystemExit("使い方：tameshi_a.py <一時の場所> <kotei980.json> <表> [--nokosu]")
    sys.exit(main(os.path.abspath(a[0]), os.path.abspath(a[1]), os.path.abspath(a[2]), "--nokosu" in sys.argv))
