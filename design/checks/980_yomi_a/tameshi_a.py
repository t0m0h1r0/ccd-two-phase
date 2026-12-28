"""yomi_a.py を、作った入力と偽の門で確かめる。tameshi_a.py <一時の場所（無いこと）> <kotei980.json> <表 980_LINES.md> [--nokosu]
一時の場所に木を作り、yomi_a.py の写しと偽の tools/ops/open_gate.py を置く。偽の門が使われる事を先に確かめ、外れたら何も試さない。
実の走りは読まない。偽の置き場は段 1 の 12 本（320 歩、状態のファイルは s_000 のほか空）。"""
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
NAMES = [f"S{i}_{d}_24_1" for i in (0, 1) for d in "lh"] + [f"S2_{d}_24_{p}" for d in "lh" for p in "123"] + [f"MA_{d}_24_1" for d in "lh"]
M, TAU, GAMMA, R, NC = 320, 1.0 / 320, 0.1, 0.26, 16
DELTA, E0, LEN = 0.001 / 320, 0.002, 1.6
AREA_M = ((LEN - 0.01) / 2) ** 2 / math.pi      # gamma (L - 2 sqrt(pi A)) = .001、V = .003


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def sha(f):
    with open(f, "rb") as h: return hashlib.sha256(h.read()).hexdigest()


def curve(Y, uneven):
    """節点の円（中心はずらさない）を通る 5 次の曲線の係数"""
    F0 = [float(v) for v in Y.basis()[0]]
    A = np.zeros((NC, NC))
    for j in range(NC):
        for a in range(6): A[j, (j + a - 2) % NC] += F0[a]
    t = 2 * np.pi * np.arange(NC) / NC
    if uneven: t = t + 0.02 * np.sin(2 * t + 0.7)
    z = 0.5 + 0.5j + R * np.exp(1j * t)
    return np.linalg.solve(A, z.real) + 1j * np.linalg.solve(A, z.imag)


def spec_base(name, bn):
    kind = name.split("_")[0]
    if kind == "MA":
        return dict(phi=[DELTA] * M, d=[0.0] * M, seam=[0.0] * M, u=[0.01] * (M + 1), spd=[0.02] * (M + 1), area=[AREA_M] * (M + 1),
                    dual=1e-18, n_pts=1000)
    u = 1e-13 if kind in ("S0", "S1") else 0.5 * bn[name]
    return dict(phi=[1e-24] * M, d=[0.0] * M, seam=[0.0] * M, u=[u] * (M + 1), spd=[1e-12 if kind != "S2" else 1e-5] * (M + 1),
                area=[math.pi * R * R] * (M + 1), dual=1e-16, n_pts=1000)


def write_run(dan1, name, sp, meta, head_edit=None, rows_edit=None, bn_scale=1.0, touch_states=False):
    d = os.path.join(dan1, name); os.makedirs(d, exist_ok=True)
    kind, drop = name.split("_")[0], name.split("_")[1]
    c = meta["curve"][name]
    head = dict(name=name, hyou=meta["hyou"], kn=True, N=24, M=M, tau=TAU, SGM=GAMMA, R=R, rL=0.001 if drop == "l" else 1.0,
                rH=1.0 if drop == "l" else 0.001, muL=0.01, muH=0.01, start_sha256=hashlib.sha256(c.tobytes()).hexdigest(),
                sha256={"kotei980.json": meta["kotei"]})
    if head_edit: head.update(head_edit)
    rows = [dict(head=head), dict(lines=dict(curve=1.0))]
    E = E0 if kind == "MA" else 0.0
    rec = lambda k: dict(k=k, u_rho=sp["u"][k], umax_L=sp["spd"][k], umax_H=sp["spd"][k] / 2, area=sp["area"][k], e_L=float("nan"))
    rows.append(dict(rec=rec(0)))
    for n in range(M):
        after = E + sp["d"][n] - sp["phi"][n]
        kn = dict(L0=LEN, L1=LEN, work_s=0.0, work_e=0.0, drop=0.0, mu=0.0, dA=0.0, dual_s=sp["dual"], dual_e=sp["dual"],
                  n_pts=sp["n_pts"], n_curve=800, sg=GAMMA)
        r = rec(n + 1); r.update(E_step=dict(before=E, after=after, visc=sp["phi"][n]), kn=kn, work=0.0, dsurf=0.0, stop=dict(theta=1e-18, map=1e-18))
        rows.append(dict(rec=r)); E = after + sp["seam"][n]
    rows.append(dict(done=True, E_next=[E, 0.0]))
    if rows_edit: rows = rows_edit(rows)
    with open(d + "/log", "w") as f: f.writelines(json.dumps(q) + "\n" for q in rows)
    with open(d + "/gate.jsonl", "w") as f: f.write(json.dumps(dict(k=1)) + "\n")
    with open(d + "/deguchi.json", "w") as f: json.dump(dict(name=name, steps=M, log_sha256=sha(d + "/log"), gate_sha256=sha(d + "/gate.jsonl")), f)
    np.savez(d + "/s_000.npz", c1=c, y1=np.zeros(1), cells=np.zeros(2, int))
    if kind[0] == "S":
        with open(d + "/bn.json", "w") as f: json.dump(dict(name=name, B_N=repr(meta["bn"][name] * bn_scale)), f)
    if touch_states:
        for i in range(1, M + 1):
            open(f"{d}/s_{i:03d}.npz", "w").close(); open(f"{d}/st_{i:03d}.npz", "w").close()


def at(lst, i, v):
    lst[i] = v


def main(tmp, kotei, table, keep):
    os.makedirs(tmp)          # 在れば止まる（他の物を消さないため）
    tool = tmp + "/tree/design/checks/980_yomi_a"; ops = tmp + "/tree/tools/ops"; dan1 = tmp + "/dan1"
    os.makedirs(tool); os.makedirs(ops)
    shutil.copy(HERE + "/yomi_a.py", tool + "/yomi_a.py")
    with open(ops + "/open_gate.py", "w") as f: f.write(FAKE)
    allow = lambda *g: open(ops + "/allow.txt", "w").write(" ".join(g))
    results = []

    def run(label, out="out.json", dan=None):
        o = f"{tmp}/{out}"
        if os.path.exists(o): os.remove(o)
        p = subprocess.run([sys.executable, "-I", tool + "/yomi_a.py", dan or dan1, kotei, table, o], capture_output=True, text=True)
        return p, (json.load(open(o)) if os.path.exists(o) else None)

    def check(label, cond, info=""):
        results.append(bool(cond)); print(("OK " if cond else "NG ") + label + ("" if cond else " : " + str(info)[:600]))

    # --- 偽の門が使われる事（走りの置き場が無いまま、全部断る） ---
    allow()
    p, q = run("deny", dan=tmp + "/nai")
    called = os.path.exists(ops + "/calls.txt") and open(ops + "/calls.txt").read().count("FAKE ") == 2
    check("偽の門が使われ、全部断ると出力が無い", p.returncode == 1 and q is None and called and "FAKE-GATE" in p.stderr, p.stderr)
    if not results[-1]: raise SystemExit("偽の門が使われていない：止める")

    Y = load(tool + "/yomi_a.py", "yomi_copy")
    curves = {n: curve(Y, n.startswith("S2")) for n in NAMES}
    bn = {n: Y.bn_value(curves[n], GAMMA) for n in NAMES if n[0] == "S"}
    check("等間隔の円の B_N が 980_dai の README の値 2.203e-7 と合う", math.isclose(bn["S0_l_24_1"], 2.203e-7, rel_tol=5e-4), bn["S0_l_24_1"])
    meta = dict(curve=curves, bn=bn, hyou=sha(table), kotei=sha(kotei))
    base = {n: spec_base(n, bn) for n in NAMES}
    for n in NAMES: write_run(dan1, n, base[n], meta, touch_states=True)

    allow("980-M4abc-dan1")
    p, q = run("M only")
    ok = q and not any(q["runs"][n]["complete"] for n in NAMES if n[0] == "S") and q["sheets"]["S"]["word"] is None and q["sheets"]["MA"]["word"] == "条件付き"
    check("片方の組だけの許し：S は開かない、MA は読む", ok, p.stderr or q["sheets"])
    allow("980-S-dan1", "980-M4abc-dan1")

    p, q = run("all pass")
    r = q["runs"] if q else {}
    good = q and all(x["complete"] and x["hyou_ok"] for x in r.values()) and not any(v["pass"] is False for x in r.values() for v in x["lines"].values())
    good = good and all(r[n]["lines"][k]["pass"] for n in r if n.startswith("MA") for k in ("1", "1a", "2", "3", "4"))
    good = good and r["S0_l_24_1"]["lines"]["5"]["pass"] and r["S2_l_24_1"]["lines"]["7"]["pass"] and r["S2_l_24_1"]["lines"]["8"]["pass"] is None
    check("全部通る：MA は条件付き（行 6）、S は語を出さない（線 6・8）", good and q["sheets"]["MA"] == dict(q["sheets"]["MA"], row=6, word="条件付き") and q["sheets"]["S"]["word"] is None, p.stderr or q["sheets"])
    F2 = 80 * (3e-16 + math.sqrt(1e-24 / (TAU * 0.01)) * 2e-18) + 10 * 1e-13
    check("F の手の数（S0 と S2）", math.isclose(r["S0_l_24_1"]["F"], 320 *(3e-16 + math.sqrt(1e-24 / (TAU * 0.01)) * 2e-18), rel_tol=1e-9)
          and math.isclose(r["S2_h_24_3"]["F"], F2, rel_tol=1e-9) and r["MA_l_24_1"]["F"] is None, (r["S0_l_24_1"]["F"], r["S2_h_24_3"]["F"]))

    def case(label, name, edit, expect, **kw):
        """1 本だけ替えて読み、戻す。expect(run, q) -> bool"""
        sp = copy.deepcopy(base[name]); edit(sp); write_run(dan1, name, sp, meta, **kw)
        p, q = run(label)
        x = q["runs"][name] if q else None
        check(label, q is not None and expect(x, q), p.stderr or (x, q["sheets"]))
        write_run(dan1, name, base[name], meta)

    failed = lambda x: sorted(k for k, v in x["lines"].items() if v["pass"] is False)
    fail_only = lambda lines, sheet, row: (lambda x, q: x["complete"] and failed(x) == lines and q["sheets"][sheet]["word"] == "未達" and q["sheets"][sheet]["row"] == row)
    ma = "MA_l_24_1"
    case("線 1 だけ外れる", ma, lambda s: (at(s["phi"], 9, 0.0), at(s["seam"], 9, 1e-9)), fail_only(["1"], "MA", 5))
    case("線 1a だけ外れる", ma, lambda s: (at(s["d"], 9, DELTA / 2), at(s["seam"], 9, -DELTA / 2)), fail_only(["1a"], "MA", 5))
    case("線 2 と 4 が外れる（線 2 だけは作れない）", ma, lambda s: (at(s["phi"], 9, 5e-6), at(s["seam"], 9, 5e-6)), fail_only(["2", "4"], "MA", 5))
    case("線 3 だけ外れる", ma, lambda s: (at(s["phi"], 9, 0.0), at(s["seam"], 9, -5e-5)), fail_only(["3"], "MA", 5))
    case("線 4 だけ外れる", ma, lambda s: (at(s["phi"], 9, 0.0), at(s["seam"], 9, -5e-6), at(s["phi"], 19, 5e-6), at(s["seam"], 19, 5e-6)), fail_only(["4"], "MA", 5))
    case("線 5 だけ外れる（u_rho）", "S1_h_24_1", lambda s: at(s["u"], 320, 2e-11), fail_only(["5"], "S", 4))
    case("線 5 だけ外れる（速さ）", "S0_l_24_1", lambda s: at(s["spd"], 3, 2e-9), fail_only(["5"], "S", 4))
    case("線 7 だけ外れる（u_rho）", "S2_l_24_2", lambda s: at(s["u"], 200, 1.03 * bn["S2_l_24_2"]), fail_only(["7"], "S", 4))
    case("線 7 の内（1.01 B_N）", "S2_l_24_2", lambda s: at(s["u"], 200, 1.01 * bn["S2_l_24_2"]), lambda x, q: x["lines"]["7"]["pass"] is True)
    case("線 7 だけ外れる（速さ）", "S2_h_24_1", lambda s: at(s["spd"], 1, 7e-4), fail_only(["7"], "S", 4))
    case("線 8 だけ外れる（面積）", "S2_h_24_2", lambda s: at(s["area"], 100, s["area"][0] + 1e-9), fail_only(["8"], "S", 4))
    case("線 5 の外で F > 1e-11：行 3、組の語は出さない", "S1_l_24_1", lambda s: (at(s["u"], 5, 2e-11), s.update(dual=1e-13)),
         lambda x, q: failed(x) == ["5"] and "S1_l_24_1=行3 判定不能" in q["sheets"]["S"]["note"] and q["sheets"]["S"]["word"] is None)
    case("S2 の u_rho が 1e-11 以下：行 2", "S2_l_24_1", lambda s: s.update(u=[1e-12] * 321),
         lambda x, q: "S2_l_24_1=行2 判定不能" in q["sheets"]["S"]["note"])
    case("MA の散逸が小さい：行 3", ma, lambda s: s.update(phi=[DELTA / 100] * M),
         lambda x, q: q["sheets"]["MA"]["word"] == "判定不能" and q["sheets"]["MA"]["row"] == 3)
    case("MA の許しが線に近い：行 4", ma, lambda s: s.update(n_pts=10 ** 9),
         lambda x, q: q["sheets"]["MA"]["word"] == "判定不能" and q["sheets"]["MA"]["row"] == 4)

    def rows_case(label, name, fn, hyou_ok=True, **kw):
        sheet = "MA" if name.startswith("MA") else "S"
        case(label, name, lambda s: None, lambda x, q: x["complete"] is False and x["hyou_ok"] is hyou_ok and q["sheets"][sheet]["word"] is None
             and q["sheets"][sheet]["row"] is None and all(v["pass"] is None for v in x["lines"].values()), rows_edit=fn, **kw)

    def edit_rec(k, f):
        def g(rows):
            f(rows[2 + k]["rec"]); return rows
        return g

    rows_case("歩の欠け", ma, lambda rows: rows[:50] + rows[51:])
    rows_case("欄の欠け（dual_s）", ma, edit_rec(7, lambda r: r["kn"].pop("dual_s")))
    rows_case("欄の欠け（stop.theta）", "S0_h_24_1", edit_rec(7, lambda r: r["stop"].pop("theta")))
    rows_case("NaN", "S0_l_24_1", edit_rec(3, lambda r: r.update(u_rho=float("nan"))))
    rows_case("非有限（inf）", ma, edit_rec(3, lambda r: r["E_step"].update(visc=float("inf"))))
    rows_case("終わりの行が無い", ma, lambda rows: rows[:-1])
    rows_case("途中で止まった", ma, lambda rows: rows[:40] + [dict(died=38, why="x")])
    rows_case("hyou の違い", "S2_l_24_3", None, hyou_ok=False, head_edit=dict(hyou="0" * 64))
    rows_case("B_N が合わない", "S2_l_24_3", None, bn_scale=1 + 1e-9)
    rows_case("head の物性が違う", ma, None, head_edit=dict(muL=0.02))

    def file_case(label, path, sheet):
        full = f"{dan1}/{path}"; os.rename(full, full + ".aside")
        p, q = run(label)
        check(label, q and q["runs"][path.split("/")[0]]["complete"] is False and q["sheets"][sheet]["word"] is None, p.stderr)
        os.rename(full + ".aside", full)

    file_case("状態のファイルの欠け", "MA_h_24_1/s_200.npz", "MA")
    file_case("deguchi.json の欠け", "MA_h_24_1/deguchi.json", "MA")
    case("恒等式の外れが ident_dn_max に出る", ma, lambda s: None,
         lambda x, q: math.isclose(x["ident_dn_max"], 1e-7, rel_tol=1e-6),
         rows_edit=edit_rec(4, lambda r: r["kn"].update(drop=1e-7)))
    print(f"{sum(results)}/{len(results)} 期待どおり")
    if not keep: shutil.rmtree(tmp)
    return 0 if all(results) else 1


if __name__ == "__main__":
    a = [v for v in sys.argv[1:] if v != "--nokosu"]
    if len(a) != 3: raise SystemExit("使い方：tameshi_a.py <一時の場所> <kotei980.json> <表> [--nokosu]")
    sys.exit(main(os.path.abspath(a[0]), os.path.abspath(a[1]), os.path.abspath(a[2]), "--nokosu" in sys.argv))
