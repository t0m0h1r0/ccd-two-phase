"""yomi_a_dan3.py（M4 の流し直しの段 3、格子 48 の 2 本）を、作った入力と偽の門で確かめる。
tameshi_a_dan3.py <一時の場所（無いこと）> <表 980_LINES_M4_256.md> [--nokosu]
一時の場所に木を作り、yomi_a_dan3.py の写しと偽の tools/ops/open_gate.py を置く。偽の門が使われる事を先に確かめ、外れたら何も試さない。
実の走りも実の kotei980.json も読まない（数の紙は、表の数を写して作る）。偽の置き場は MA_l_48_1・MA_h_48_1（1280 歩）。"""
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
VER, GROUP = "cda161667c80a5208f7cf85c57c653155624541b", "980-M4abc-256-dan3"
D, E = NAMES = ["MA_l_48_1", "MA_h_48_1"]
M, GAMMA, R, NC = 1280, 0.1, 0.26, 16
DELTA, E0, LEN = 0.001 / M, 0.002, 1.6
AREA_M = ((LEN - 0.01) / 2) ** 2 / math.pi      # gamma (L - 2 sqrt(pi A)) = .001、V = .003
NAN = float("nan")


def sha(f):
    with open(f, "rb") as h: return hashlib.sha256(h.read()).hexdigest()


def fake_kotei(hyou):
    v = lambda x: {"v": x}
    drop = lambda rho: dict(gamma=v(GAMMA), rho_omoi=v(rho), mu=v(0.01))
    far = dict(mu_omoi=v(0.01), mu_karui=v(1e-4))
    return dict(M=dict(l=drop(1.0), h=drop(1.0), l100=far, h100=far, R=v(R), T=v(1.0)),
                kyotsu=dict(mitsudohi=v(1000.0), tau_h2=v(1.8)), hyou=dict(M4=v(hyou)))


def spec_base():
    return dict(phi=[DELTA] * M, d=[0.0] * M, seam=[0.0] * M, u=[0.01] * (M + 1), n_pts=1000, L0=[LEN] * M, L1=[LEN] * M)


def write_run(hon, name, sp, meta, head_edit=None, rows_edit=None):
    d = os.path.join(hon, name); os.makedirs(d, exist_ok=True)
    drop = name.split("_")[1]
    c = np.exp(2j * np.pi * np.arange(NC) / NC) * R + 0.5 + 0.5j
    for k in range(M + 1):
        if not os.path.exists(f"{d}/s_{k:03d}.npz"):
            np.savez(f"{d}/s_{k:03d}.npz", c1=c, y1=np.zeros(1), cells=np.zeros(2, int))
            if k: np.savez(f"{d}/st_{k:03d}.npz", cm=c, ym=np.zeros(1))
    head = dict(name=name, hyou=meta["hyou"], ten=256, kn=True, N=48, M=M, tau=1.0 / M, SGM=GAMMA, R=R, rL=0.001 if drop == "l" else 1.0,
                rH=1.0 if drop == "l" else 0.001, muL=0.01, muH=0.01, start_sha256=hashlib.sha256(c.tobytes()).hexdigest(),
                sha256={"kotei980.json": meta["kotei"]})
    if head_edit: head.update(head_edit)
    rows = [dict(head=head), dict(lines=dict(curve=1.0, solve=1.0, theta=1.0, map=1.0), CQ=0.01)]
    En = E0
    rec = lambda k: dict(k=k, cells=[0, 0], u_rho=sp["u"][k], umax_L=0.02, umax_H=0.01, area=AREA_M, e_L=NAN)
    rows.append(dict(rec=rec(0)))
    for n in range(M):
        after = En + sp["d"][n] - sp["phi"][n]
        kn = dict(L0=sp["L0"][n], L1=sp["L1"][n], work_s=0.0, work_e=0.0, drop=0.0, mu=0.0, dA=0.0, dual_s=1e-18, dual_e=1e-18,
                  n_pts=sp["n_pts"], n_curve=800, sg=GAMMA)
        r = rec(n + 1); r.update(E_step=dict(before=En, after=after, visc=sp["phi"][n]), kn=kn, work=0.0, dsurf=GAMMA * (sp["L1"][n] - sp["L0"][n]),
                                 stop=dict(curve=1e-18, solve=1e-18, theta=1e-18, map=1e-18))
        rows.append(dict(rec=r)); En = after + sp["seam"][n]
    rows.append(dict(done=True, secs=1.0, cpu=1.0, peak_GB=0.5, E_next=[En, 0.0]))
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


def main(tmp, table, keep):
    os.makedirs(tmp)          # 在れば止まる（他の物を消さないため）
    tool = tmp + "/tree/design/checks/980_yomi_a"; ops = tmp + "/tree/tools/ops"; hon = tmp + "/hon"
    os.makedirs(tool); os.makedirs(ops); os.makedirs(hon)
    shutil.copy(HERE + "/yomi_a_dan3.py", tool + "/yomi_a_dan3.py")
    with open(ops + "/open_gate.py", "w") as f: f.write(FAKE)
    kotei = tmp + "/kotei980.json"
    with open(kotei, "w") as f: json.dump(fake_kotei(sha(table)), f)

    def allow(*g):
        with open(ops + "/allow.txt", "w") as f: f.write(" ".join(g))
    results = []

    def run(dan=None, tbl=None, kt=None):
        o = f"{tmp}/out.json"
        if os.path.exists(o): os.remove(o)
        p = subprocess.run([sys.executable, "-I", "-B", tool + "/yomi_a_dan3.py", dan or hon, kt or kotei, tbl or table, o], capture_output=True, text=True)
        return p, (json.load(open(o)) if os.path.exists(o) else None)

    def check(label, cond, info=""):
        results.append(bool(cond)); print(("OK " if cond else "NG ") + label + ("" if cond else " : " + str(info)[:600]))

    def calls():
        return open(ops + "/calls.txt").read().splitlines() if os.path.exists(ops + "/calls.txt") else []

    # --- 偽の門が使われる事 ---
    allow()
    p, q = run(dan=tmp + "/nai")
    check("偽の門が使われ、表の版と段 3 の組の名で 1 回だけ呼ばれ、断ると出力が無い",
          p.returncode == 1 and q is None and calls() == [f"FAKE {VER} {GROUP}"] and "FAKE-GATE" in p.stderr, (calls(), p.stderr))
    if not results[-1]: raise SystemExit("偽の門が使われていない：止める")
    allow("980-M4abc-256-dan1", "980-M4abc-256-dan2", "980-M4abc-dan3")
    p, q = run(dan=tmp + "/nai")
    check("段 1・段 2・前の版の組の許しでは開かない", p.returncode == 1 and q is None and "FAKE-GATE" in p.stderr, p.stderr)
    allow("980-M4abc-256-dan2", GROUP)

    meta = dict(hyou=sha(table), kotei=sha(kotei))
    base = spec_base()
    for n in ["MA_l_24_1", "MA_l_36_1", "MC_h_36_1", "S2_l_48_1"]:      # 開けば止まらなくなる物
        os.makedirs(f"{hon}/{n}"); os.mkfifo(f"{hon}/{n}/log")

    stopped = lambda s: s["word"] is None and s["row"] is None and s["note"].startswith("complete でない走りが在るので語を出さない")
    p, q = run()
    check("まだ流していない：2 本を名指し、語を出さない", q and stopped(q["sheets"]["MA48"]) and all(f"{n}（" in q["sheets"]["MA48"]["note"] and not q["runs"][n]["complete"] for n in NAMES), p.stderr or q)

    for n in NAMES: write_run(hon, n, base, meta)
    p, q = run()
    s = q["sheets"]["MA48"] if q else {}
    check("2 本とも内：48 だけを読み、語はまだ出ない。段 1・2 の字は無い",
          q and set(q["runs"]) == set(NAMES) and set(q["sheets"]) == {"MA48"}
          and all(x["complete"] and x["hyou_ok"] and "jigo" not in x and all(x["lines"][k]["pass"] is True for k in ("1", "1a", "2", "3", "4")) for x in q["runs"].values())
          and s["word"] is None and s["note"].startswith("語はまだ出ない") and not any(w in s["note"] for w in ("事後", "段 1", "段 2", "格子 24")), p.stderr or q)

    p, q = run(tbl=kotei)
    check("渡した表の SHA-256 が違う：走りを読まずに止まる", p.returncode == 1 and q is None and "SHA-256" in p.stderr, p.stderr)
    with open(tmp + "/kotei_bad.json", "w") as f: json.dump(fake_kotei("0" * 64), f)
    p, q = run(kt=tmp + "/kotei_bad.json")
    check("kotei の hyou.M4 が違う：走りを読まずに止まる", p.returncode == 1 and q is None and "SHA-256" in p.stderr, p.stderr)

    def case(label, edits, expect):
        for n, kw in edits.items():
            kw = dict(kw); sp = copy.deepcopy(base); kw.pop("spec", lambda s: None)(sp); write_run(hon, n, sp, meta, **kw)
        p, q = run()
        check(label, q is not None and expect(q["runs"], q["sheets"]["MA48"]), p.stderr or q)
        for n in edits: write_run(hon, n, base, meta)

    failed = lambda x: sorted(k for k, v in x["lines"].items() if v["pass"] is False)
    no_lines = lambda x: not x["complete"] and all(v["pass"] is None for v in x["lines"].values())
    word = lambda s, w, row: s["word"] == w and s["row"] == row
    line1 = lambda s: (at(s["phi"], 9, 0.0), at(s["seam"], 9, 1e-9))
    out = lambda lines: (lambda r, s: r[D]["complete"] and failed(r[D]) == lines and word(s, "未達", 5))
    held = lambda why: (lambda r, s: no_lines(r[D]) and stopped(s) and f"{D}（{why}" in s["note"])

    # --- 線と、語の行 ---
    case("線 1 だけ外", {D: dict(spec=line1)}, out(["1"]))
    case("線 1a だけ外", {D: dict(spec=lambda s: (at(s["d"], 9, DELTA / 2), at(s["seam"], 9, -DELTA / 2)))}, out(["1a"]))
    case("線 2 と 4 が外", {D: dict(spec=lambda s: (at(s["phi"], 9, 5e-6), at(s["seam"], 9, 5e-6)))}, out(["2", "4"]))
    case("線 3 だけ外", {D: dict(spec=lambda s: (at(s["phi"], 9, 0.0), at(s["seam"], 9, -5e-5)))}, out(["3"]))
    case("線 4 だけ外", {D: dict(spec=lambda s: (at(s["phi"], 9, 0.0), at(s["seam"], 9, -5e-6), at(s["phi"], 19, 5e-6), at(s["seam"], 19, 5e-6)))}, out(["4"]))
    case("何も起きていない（散逸が小さい）：行 3 判定不能", {D: dict(spec=lambda s: s.update(phi=[DELTA / 100] * M))}, lambda r, s: word(s, "判定不能", 3))
    case("許しが線に近い：行 4 判定不能", {D: dict(spec=lambda s: s.update(n_pts=10 ** 9))}, lambda r, s: word(s, "判定不能", 4))
    case("片方が行 3、片方が線の外れ：未達が先", {D: dict(spec=lambda s: s.update(phi=[DELTA / 100] * M)), E: dict(spec=line1)}, lambda r, s: word(s, "未達", 5))

    # --- 版・設定・始めの照らしと、止まり・欠け ---
    case("ten が 64：INVALID", {D: dict(head_edit=dict(ten=64))}, held("INVALID：ten"))
    case("hyou が違う：INVALID", {D: dict(head_edit=dict(hyou="0" * 64))}, held("INVALID：hyou"))
    case("ten 違い ＋ died：INVALID が先", {D: dict(head_edit=dict(ten=64), rows_edit=died)}, held("INVALID：ten"))
    case("kotei の SHA-256 が違う頭", {D: dict(head_edit=dict(sha256={"kotei980.json": "0" * 64}))}, held("head の kotei980.json"))
    case("頭の歩の数が 720", {D: dict(head_edit=dict(M=720))}, held("head の格子か歩の数"))
    case("頭の格子が 36", {D: dict(head_edit=dict(N=36))}, held("head の格子か歩の数"))
    case("頭の粘性が違う", {D: dict(head_edit=dict(muL=0.02))}, held("head の muL"))
    case("歩が足りない（最後の歩の行が無い）", {D: dict(rows_edit=lambda rows: rows[:-2] + rows[-1:])}, held("歩の欠けか重なり"))
    case("died：名指して語を出さない", {D: dict(rows_edit=died)}, held("途中で止まった（died）"))
    case("使う欄が inf：名指して語を出さない", {D: dict(rows_edit=edit_rec(3, lambda r: r["E_step"].update(visc=float("inf"))))}, held("有限の数でない欄"))
    case("線に使わない欄（u_rho）が NaN：FAIL にせず、名指して語を出さない", {D: dict(rows_edit=edit_rec(3, lambda r: r.update(u_rho=NAN)))}, held("有限の数でない欄"))

    full = f"{hon}/{E}/deguchi.json"; os.rename(full, full + ".aside")
    p, q = run()
    check("deguchi.json の欠け：名指して語を出さない", q and no_lines(q["runs"][E]) and stopped(q["sheets"]["MA48"]) and f"{E}（" in q["sheets"]["MA48"]["note"], p.stderr or q)
    os.rename(full + ".aside", full)

    print(f"{sum(results)}/{len(results)} 期待どおり")
    if not keep: shutil.rmtree(tmp)
    return 0 if all(results) else 1


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if v != "--nokosu"]
    if len(a) != 2: raise SystemExit("使い方：tameshi_a_dan3.py <一時の場所> <表> [--nokosu]")
    sys.exit(main(os.path.abspath(a[0]), os.path.abspath(a[1]), "--nokosu" in sys.argv))
