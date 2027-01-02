"""#1352: 走りの lambda が定義書の根に居たかを、保存した状態から判じる（紙 kami.md 版 7。版 7 のこの字は一度も流していない）。

JUDGE_FIXED が False の間は、走りを 1 つも開かずに止まる（True にする手順は紙の「開く手順」）。
judge() は JUDGE_FIXED を見ない（対照は直接呼ぶ）。

hanji1352.py --ki TREE --oya64 DIR64 --oya256 DIR256 --kotei REV --out OUT [--akenai name,name]
  TREE   走りの版 7b53d457 の木（読み込む .py は全部、git の中身と照らす）
  DIR64  S の 10 本の置き場の親（64 点）／DIR256  M4 の 2 本の置き場の親（256 点）
  REV    固定の版（main の許しの行「許す：REV 1352-lambda-dan1」の字。40 桁の commit）
  OUT    出力の置き場（在る出力は上書きしない）
  --akenai  主が「読み終えた」を確かめられなかった走り（開かず、「開いていない」と数える）
出す物：hanji1352.json（走りごとの語・終わりの語・訳ごとの歩の数と番号）と、
hanji1352_dm.json（歩ごとの順と、紙の 5 節の量。列は DM_COLS）。ほかの値と道は出さない。
"""
import argparse
import contextlib
import hashlib
import io
import json
import math
import os
import subprocess
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))          # design/checks/1352_lambda_ran に置く前提
MYPATH = "design/checks/1352_lambda_ran/hanji1352.py"
KUMI = "1352-lambda-dan1"
JUDGE_FIXED = False        # 版 6 では False。True にするのは紙の「開く手順」の 3 だけ

# ---- 固定の字（紙の 1・3 節） ----
V_S = "7b53d4572e6d6eeab5b2afc6b66b8a6938dfadb9"
V_M4 = "242c7efd8fe4379ca98ec1edf45500895c6a62a0"
M4_RUNS = ("MA_l_24_1", "MA_h_24_1")
RUNS = ("S0_l_24_1", "S0_h_24_1", "MA_l_24_1", "MA_h_24_1", "S1_l_24_1", "S1_h_24_1",
        "S2_l_24_1", "S2_h_24_1", "S2_l_24_2", "S2_h_24_2", "S2_l_24_3", "S2_h_24_3")
M_STEPS, N_GRID, NC_CURVE = 320, 24, 16

# ---- 線の数（紙の 5 節） ----
ETA = 1e-9                 # 面積の線
LINE_A = 1e-10             # (a) の相対の線
KAPPA_PROD = 1.0 / 128     # 順 6
RHO_LINE, RHO_SIGN = 0.5, 0.25
ITA, INAI, MIHAN = "仮定の下で居た", "仮定の下で居ない", "未判定"

# 頭の sha256 に在り得る名と、版の木の中の道
D980, STEP = "design/checks/980_dai/", "crest/step/"
SHA_PATH = {**{f: D980 + f for f in ("run980.py", "kotei980.py", "kotei980.json", "start145.py", "mondai980.py",
                                     "nami980.py", "kn980.py")},
            **{f: STEP + f for f in ("fastA.py", "fastpy.py", "r3t.py", "r3o2.py", "r3r_d.py", "r2space.py",
                                     "r2move.py", "r3g.py", "theta.py")},
            "stop.py": STEP + "setups/stop_tau_h4/stop.py"}
SHA_MUST = ("run980.py", "kotei980.py", "kotei980.json", "stop.py", "r2move.py", "r3o2.py")

# hanji1352_dm.json の列（k のほか）
DM_COLS = ("jun", "alpha0", "s", "a", "p", "A0", "rho", "kappa", "t", "lhs_a", "rhs_a", "lhs_b", "rhs_b")


def git_bytes(tree, rev, path):
    r = subprocess.run(["git", "-C", tree, "show", f"{rev}:{path}"], capture_output=True, check=True, timeout=120)
    return r.stdout


def version_table(tree, rev):
    """版の木から、頭の sha256 の照らしの相手と、固定の表の値を作る"""
    sha = {}
    for name, path in SHA_PATH.items():
        try:
            sha[name] = hashlib.sha256(git_bytes(tree, rev, path)).hexdigest()
        except subprocess.CalledProcessError:
            pass                                    # その版に無い名が頭に在れば、照らしは落ちる
    hyou = json.loads(git_bytes(tree, rev, D980 + "kotei980.json"))["hyou"]
    return sha, hyou


def load_code(tree):
    """走りの版の関数を読み込む（読み込みの順は run980.py と同じ：fastA が先）。読み込んだ物は全部 git の中身と照らす"""
    tree = os.path.realpath(tree)
    ls = subprocess.run(["git", "-C", tree, "ls-tree", "-r", "--name-only", V_S, "--", "crest/step"],
                        capture_output=True, check=True, timeout=120).stdout.decode()
    for p in ls.split():
        if p.endswith(".py"):
            with open(os.path.join(tree, p), "rb") as f:
                assert f.read() == git_bytes(tree, V_S, p), "tree differs from the run version"
    for k, v in (("N", N_GRID), ("NC", NC_CURVE)):
        assert os.environ.setdefault(k, str(v)) == str(v), "N, NC of the environment differ from the runs"
    assert float(os.environ.get("R2ETA", "0")) == 0, "R2ETA must be 0"
    sys.dont_write_bytecode = True
    sys.path.insert(0, os.path.join(tree, "crest", "step"))
    with contextlib.redirect_stdout(io.StringIO()):
        import fastA  # noqa: F401  (基底の関数を差し替える)
        import r3t as T
        import curve
    RM = T.RM
    for m in list(sys.modules.values()):
        f = getattr(m, "__file__", None)
        if f and f.endswith(".py") and os.path.realpath(f).startswith(tree + os.sep):
            rel = os.path.relpath(os.path.realpath(f), tree)
            with open(f, "rb") as h:
                assert h.read() == git_bytes(tree, V_S, rel), "a loaded module differs from the run version"
    for name in ("fastA", "r3t", "r3o2", "r2move", "curve", "t4", "ba"):
        assert os.path.realpath(sys.modules[name].__file__).startswith(tree + os.sep), "module from outside the tree"
    assert RM.curve_ops.__name__ == "curve_ops_w" and RM.N == N_GRID and RM.NC == NC_CURVE
    return RM, curve


# ---------------- 読む所（紙の 2 節の欄だけ） ----------------
def read_head(log):
    """log の 1 行目だけを読み、要る鍵だけを返す。無ければ None"""
    try:
        with open(log, encoding="utf-8") as f:
            h = json.loads(f.readline())["head"]
        return {k: h.get(k, "<無い>") for k in ("name", "M", "N", "Nc", "ten", "hyou", "kn", "kazu", "sha256")}
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return None


def head_ok(h, name, M, table):
    """紙の 3 節。table = version_table(その走りの版)"""
    if h is None:
        return False
    sha, hyou = table
    key, ten = ("M4", 256) if name in M4_RUNS else ("SM", 64)
    got = h["sha256"]
    if not isinstance(got, dict) or not all(q in got for q in SHA_MUST):
        return False
    if any(q not in sha or got[q] != sha[q] for q in got):
        return False
    want = hyou.get(key, {}).get("v")
    return (h["name"] == name and h["M"] == M and h["N"] == N_GRID and h["Nc"] == NC_CURVE and h["ten"] == ten
            and want is not None and h["hyou"] == want and h["kn"] is True and h["kazu"] is None)


def read_rows(log):
    """歩の行の k と、終わりの語だけを取り出す。(k の集まり, 2 度出た k, 終わりの語)"""
    seen, twice, end = set(), set(), None
    with open(log, encoding="utf-8") as f:
        for line in f:
            try:
                q = json.loads(line)
            except ValueError:
                break
            if "rec" in q:
                k = q["rec"].get("k")
                if k in seen:
                    twice.add(k)
                seen.add(k)
            for w in ("done", "paused", "died"):
                if w in q:
                    end = w
            if "resumed" in q:
                end = None
            del q
    return seen, twice, end


def loadz(path, key):
    """npz の 1 つの欄だけを読む"""
    import numpy as np
    with np.load(path, allow_pickle=False) as q:
        return q[key].copy()


# ---------------- d_m と歩ごとの数（紙の 4 節） ----------------
def mgamma(RM, cm):
    """(M_Gamma(cm), grad A(cm), d_m)。cm の空間の点で、curve_ops_w の字のとおり"""
    import numpy as np
    P = RM.space(cm)
    ops = RM.curve_ops(P["S"], P["op"])
    gA, Phi = ops[3], ops[5]
    sp = np.hypot(*P["S"].Xp.T)
    Mg = (Phi * (P["S"].wsig * sp)) @ Phi.T
    MG = np.zeros((2 * NC_CURVE,) * 2)
    for j in range(2):
        MG[j::2, j::2] = Mg
    return MG, gA, P["d"]


def quantities(RM, curve, cm, c_prev, c1, A0, d=None):
    """judge() に渡す歩の数。面積は curve.area_quad、c1 と前の歩の grad A は gradA。
    (a) の行列と右辺は、保存した段の曲線 cm（予測の曲線 c~）の上で作る。
    d は対照だけが渡す（(a) は cm のまま当てる）"""
    import numpy as np
    MG, gA, dm = mgamma(RM, cm)
    if d is None:
        d = dm
    alpha0, s = float(RM.gradA(c_prev) @ d), float(RM.gradA(c1) @ d)
    a = float(curve.area_quad(RM.cfrom(d)))
    A1 = float(curve.area_quad(c1))
    At = None
    if alpha0 > 0:                                  # t = A0/alpha0 は順 3 より後だけに要る
        At = float(curve.area_quad(RM.cfrom(RM.cvec(c1) + (A0 / alpha0) * d)))
    return dict(d_ok=bool(np.isfinite(d).all()),
                lhs_a=float(np.linalg.norm(MG @ d - gA)), rhs_a=LINE_A * float(np.linalg.norm(gA)),
                alpha0=alpha0, s=s, a=a, A0=A0, A1=A1, p=A1 - A0, At=At)


def read_step(RM, curve, rundir, k, A0):
    """(訳, None) か (None, 歩の数)"""
    import numpy as np
    try:
        cm = loadz(f"{rundir}/st_{k:03d}.npz", "cm")
        c_prev = loadz(f"{rundir}/s_{k - 1:03d}.npz", "c1")
        c1 = loadz(f"{rundir}/s_{k:03d}.npz", "c1")
    except Exception:                      # 無い・壊れた・欄が無い（例外の字は出さない）
        return "欄", None
    if any(q.shape != (NC_CURVE,) for q in (cm, c_prev, c1)):
        return "欄", None
    if not all(np.isfinite(q).all() for q in (cm, c_prev, c1)):
        return "欄", None
    return None, quantities(RM, curve, cm, c_prev, c1, A0)


def read_run(RM, curve, rundir, name, table, M=M_STEPS):
    """1 本を読む（判じない）。版の照らしが通らなければ、頭のほかは何も開かない"""
    log = f"{rundir}/log"
    if not head_ok(read_head(log), name, M, table):
        return dict(name=name, M=M, end=None, steps={k: ("版", None) for k in range(1, M + 1)})   # 終わりの語も開かない
    seen, twice, end = read_rows(log)
    try:
        A0 = float(curve.area_quad(loadz(f"{rundir}/s_000.npz", "c1")))
    except Exception:
        A0 = None                           # 面積の欄には替えない
    steps = {}
    for k in range(1, M + 1):
        if k not in seen:
            steps[k] = ("走りが途中", None)
        elif k in twice or A0 is None:
            steps[k] = ("欄", None)
        else:
            steps[k] = read_step(RM, curve, rundir, k, A0)
    return dict(name=name, M=M, end=end, steps=steps)


# ---------------- 判じ（紙の 5 節。固定は V 検証） ----------------
def derive(v):
    """t・rho・kappa と (b) の左辺・右辺。alpha0 > 0 でない時は数えない（None）"""
    if not v["alpha0"] > 0:
        return dict(t=None, rho=None, kappa=None, lhs_b=None, rhs_b=None)
    al, s, a, A0 = v["alpha0"], v["s"], v["a"], v["A0"]
    t = A0 / al
    At = v["At"] if v["At"] is not None else math.nan
    return dict(t=t, rho=s / al, kappa=abs(a) * A0 / al / al,
                lhs_b=abs(At - v["A1"] - t * s - t * t * a), rhs_b=ETA * A0)


def judge(v):
    """1 歩の (順, 語, 訳 か None)。v = quantities() の歩の数。上から当たる物 1 つ"""
    w = derive(v)
    nums = [v[q] for q in ("lhs_a", "rhs_a", "alpha0", "s", "a", "A0", "p")]
    nums += [x for x in w.values() if x is not None]
    if not v["d_ok"] or not all(math.isfinite(x) for x in nums):
        return 1, MIHAN, "欄"
    if v["lhs_a"] > v["rhs_a"]:
        return 2, MIHAN, "行列"
    if v["alpha0"] <= 0:
        return 3, MIHAN, "前提"
    if w["lhs_b"] > w["rhs_b"]:
        return 4, MIHAN, "積み方"
    if w["kappa"] <= ETA:
        return 5, MIHAN, "1 次式と分けられない"
    if (w["kappa"] + ETA) * ETA >= KAPPA_PROD:
        return 6, MIHAN, "2 つの実根が在ると言えない"
    if abs(v["p"]) > ETA * v["A0"]:
        sign = "正" if w["rho"] > RHO_SIGN else "負" if w["rho"] < -RHO_SIGN else "不明"
        return 7, MIHAN, "面積が合わない・" + sign
    if abs(w["rho"]) < RHO_LINE:
        return 8, MIHAN, "傾きが小さい"
    if w["rho"] >= RHO_LINE:
        return 9, ITA, None
    if w["rho"] <= -RHO_LINE:
        return 10, INAI, None
    raise AssertionError("no row of the table matched")


def run_result(ita, inai, mihan, M, end):
    if inai:
        return INAI
    if len(ita) == M and not mihan and end == "done":
        return ITA
    return MIHAN


def judge_run(r):
    ita, inai, mihan, rows = [], [], {}, []
    for k, (why, v) in r["steps"].items():
        if why is None:
            jun, word, why = judge(v)
            u = {**v, **derive(v), "jun": jun}
            rows.append([k] + [u[q] for q in DM_COLS])
        else:
            word = MIHAN
        if word == ITA:
            ita.append(k)
        elif word == INAI:
            inai.append(k)
        else:
            mihan.setdefault(why, []).append(k)
    res = dict(name=r["name"], word=run_result(ita, inai, mihan, r["M"], r["end"]), end=r["end"], M=r["M"],
               n_ita=len(ita), n_inai=len(inai), n_mihan={y: len(q) for y, q in mihan.items()},
               k_inai=inai, k_mihan=mihan)
    return res, rows


def run(a):
    import numpy as np
    sys.path.insert(0, REPO)
    from tools.ops.open_gate import require_open
    require_open(a.kotei, KUMI)                       # 許しの行が無ければ、ここで止まる（何も開いていない）
    if not JUDGE_FIXED:
        raise SystemExit("判じの式が未固定なので、走りを開かない")
    with open(os.path.abspath(__file__), "rb") as f:
        assert f.read() == git_bytes(REPO, a.kotei, MYPATH), "this script is not the fixed version"
    skip = set(q for q in a.akenai.split(",") if q)
    assert skip <= set(RUNS), "unknown name in --akenai"
    out = os.path.realpath(a.out)
    oya = {64: os.path.realpath(a.oya64), 256: os.path.realpath(a.oya256)}
    assert oya[64] != oya[256], "the two parents are the same"
    assert not any((out + os.sep).startswith(q + os.sep) for q in oya.values()), "OUT is inside the run places"
    target, target_dm = os.path.join(out, "hanji1352.json"), os.path.join(out, "hanji1352_dm.json")
    assert not os.path.lexists(target) and not os.path.lexists(target_dm), "already judged"
    os.makedirs(out, exist_ok=True)
    np.seterr(all="ignore")
    tables = {V_S: version_table(a.ki, V_S), V_M4: version_table(a.ki, V_M4)}
    RM, curve = load_code(a.ki)
    res, dm = [], {}
    for name in RUNS:
        if name in skip:
            res.append(dict(name=name, word="開いていない"))
        else:
            m4 = name in M4_RUNS
            r = read_run(RM, curve, os.path.join(oya[256 if m4 else 64], name), name, tables[V_M4 if m4 else V_S])
            q, dm[name] = judge_run(r)
            res.append(q)
        q = res[-1]
        print(name, q["word"], q.get("end"), "居た %s 居ない %s" % (q.get("n_ita"), q.get("n_inai")),
              q.get("n_mihan", {}), flush=True)
    head = dict(kumi=KUMI, kotei=a.kotei, hashiri=dict(S=V_S, M4=V_M4), numpy=np.__version__,
                python=sys.version.split()[0], threads=os.environ.get("OMP_NUM_THREADS"))
    with open(target_dm, "x", encoding="utf-8") as f:
        json.dump(dict(head=head, columns=["k", *DM_COLS], runs=dm), f, ensure_ascii=False)
    with open(target, "x", encoding="utf-8") as f:
        json.dump(dict(head=head, runs=res), f, ensure_ascii=False, indent=1)
    return 0


def main(argv):
    p = argparse.ArgumentParser()
    for q in ("--ki", "--oya64", "--oya256", "--kotei", "--out"):
        p.add_argument(q, required=True)
    p.add_argument("--akenai", default="")
    a = p.parse_args(argv)
    warnings.filterwarnings("ignore")
    try:
        return run(a)
    except SystemExit:                                # 門の断り・未固定の断り（道も値も入らない）
        raise
    except BaseException as e:                        # 例外の字には道や値が入り得る
        tb = e.__traceback__
        while tb.tb_next is not None and tb.tb_next.tb_frame.f_code.co_filename == __file__:
            tb = tb.tb_next
        print("stopped:", type(e).__name__, "at line", tb.tb_lineno, file=sys.stderr)
        return 3


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
