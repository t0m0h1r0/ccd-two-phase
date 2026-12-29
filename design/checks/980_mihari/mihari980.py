"""#980 の形の見張り。走りが「きれいな形」かだけを見る。値は出さない（名と、きれい か 外れた項の番号だけ）。走りの置き場には書かない。
python mihari980.py --kumi Wh|B|G7|Wl1 --oki OUT --ban 40桁 --sha NAME=64桁 ... [--yuka 名=走りの置き場 ... --yuka-ban 40桁 [--yuka-sha NAME=64桁 ...]] [--repo DIR]
項：1 頭（本数・中身・版・SHA-256・設定・始めの状態）、2 died・done・歩・行、3 欄・有限・bad_w・cells・lines・門の記録、4 状態のファイル、5 床の走り、6 同じ位置の走りの始めの状態（Wh だけ）。
符号：0 全部きれい、4 きれいでない走りが在る、2 引数の誤り。"""
import sys, os, re, json, math, hashlib, argparse, itertools, subprocess, warnings
import numpy as np

REPO = "."
DAI = "design/checks/980_dai/"
HYOU = dict(                                    # 固定の表の版と道、台本の版の数の紙と欄
    Wh=("f02234a8672d408ecd2569a40c387ce7d24baaec", "design/checks/980_LINES_Wh_256.md", DAI + "kotei_wb980.json", "Wh"),
    B=("f02234a8672d408ecd2569a40c387ce7d24baaec", "design/checks/980_LINES_B_256.md", DAI + "kotei_wb980.json", "B"),
    G7=("ea294080186557580102c8af618acd27bfdeb43c", "design/checks/980_LINES_G7_256.md", DAI + "kotei980.json", "G7"),
    W=("ec57618c49f8af9b0fc9b3236569455dbcfa151c", "design/checks/980_LINES_W_light_256.md", DAI + "kotei980.json", "W"),
    SM=("f3e581bf41e6be8f880993bbf08a49eeed3b9954", "design/checks/980_LINES.md", DAI + "kotei980.json", "SM"))
KUMI = dict(
    Wh=[f"W_h_48_{p}{q}" for p in "123" for q in ("_60", "_120", "_240", "")],
    B=["B_l_48_1", "B_h_48_1"],
    Wl1=["W_l_24_1", "W_l_36_1"],
    G7=[f"{k}_l_24_1" for k in ("P0", "PS", "PL", "PSe")] + [f"{k}_{d}_36_1" for d in "hl" for k in ("P0", "PS", "PL")] + [f"{k}_{d}_36_1" for d in "lh" for k in ("P0m", "PSm")])
G7_DAN1 = {f"{k}_l_24_1" for k in ("P0", "PS", "PL", "PSe")}      # 頭は 1 本の時だけ（8195009317）
B_YUKA = ["P0_l_36_1", "P0_h_36_1"]
S0_YUKA = ("S0_h_48_1", "S0_h_24_1")      # どちらを床に使うかは、開く前に決めて書く物。引数で受ける
RATIO = {"e_L", "e_H", "st_L", "st_H", "st11_L", "st11_H"}      # 流れ 0 の相の比の欄。W の走りだけ、有限でなくてよい（8195477518。st_K は有限を求める）
S0_RATIO = RATIO | {"sat"}      # 床の S0 の走りだけ、名で 7 つは有限でなくてよい（8195448187 の 1、8199673502。st_K は有限を求める）
HIDDEN = {"r3r_d.py", "r3t.py", "r2move.py", "r3o2.py"}      # この 4 つは読まない。SHA-256 は引数で受ける
SHA_NAMES = {"run980.py", "kotei980.json", "start145.py", "kotei980.py", "mondai980.py", "nami980.py", "kn980.py", "stop.py", "fastA.py", "fastpy.py", "theta.py",      # 走りの台本が頭に書く 17 個
             "r3t.py", "r3o2.py", "r3r_d.py", "r2space.py", "r2move.py", "r3g.py"}
HEAD_KEYS = {"name", "kind", "drop", "pos", "kazu", "hyou", "notes", "ten", "kn", "U", "N", "Nc", "M", "r", "rL", "rH", "muL", "muH", "theta", "NTH", "WT", "WL", "SGM", "R", "center", "T", "tau", "force", "load", "CQ", "DEEP", "start_sha256", "sha256"}
ICHI = {"1": (0., 0.), "2": (.31, .17), "3": (.5, .23)}
KN = ["work_s", "work_e", "dual_s", "dual_e", "abs_work_s", "abs_work_e", "drop", "dA", "mu", "L0", "L1", "sg", "before", "after", "abs_visc", "abs_force", "n_pts", "n_curve", "secs", "cpu", "rss_up_GB"]
KN_U = ["work_s_U", "work_e_U", "sum_s_U", "sum_e_U", "before_U", "after_U"]
REC0 = ["E", "area", "mass_L", "mass_H", "u_rho", "umax_L", "umax_H", "dumax_L", "dumax_H", "kin_U", "surf_U", "n_own"]
WAVE = ["dG", "dw_L", "dw_H"]
STEP = ["work", "dsurf", "q_mid", "q_end", "resid", "bad_w", "step_secs", "step_cpu", "W_kappa", "rss_GB", "secs"]
STOP = {"curve", "solve", "theta", "map", "curve_it", "theta_it"}
GATE = {"k", "grad", "grad_y0", "q", "m", "eta", "kappa", "s", "st", "area", "gap", "gapmax", "omega", "qend", "W_kappa", "ratio"}
END = {"secs", "cpu", "peak_GB", "E_next"}
HABA = 1e-10      # 項 6：始めの速度 y1 の幅（8200976562）


def blob(ver, path):
    return subprocess.run(["git", "-C", REPO, "cat-file", "blob", f"{ver}:{path}"], capture_output=True, check=True).stdout


def tree(ver):
    return subprocess.run(["git", "-C", REPO, "ls-tree", "--full-tree", "-r", "--name-only", ver, "--", DAI, "crest/step"], capture_output=True, check=True, text=True).stdout.split("\n")


def num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)


def nums(v, n):
    return isinstance(v, list) and len(v) == n and all(map(num, v))


def finite(v):
    """None と有限でない数が無い"""
    if isinstance(v, dict):
        return all(map(finite, v.values()))
    if isinstance(v, list):
        return all(map(finite, v))
    if v is None:
        return False
    return not isinstance(v, float) or math.isfinite(v)


def close(a, b):
    return num(a) and math.isclose(a, b, rel_tol=1e-12, abs_tol=0.)


def pairs(p):
    d = dict(p)
    if len(d) != len(p):
        raise ValueError("dup")
    return d


def lines_of(f):
    """(行の並び（読めない行は None）, 生の行, 終わりに改行が在るか)"""
    b = open(f, "rb").read()
    end = b.endswith(b"\n")
    raw = b.split(b"\n")
    if end:
        raw = raw[:-1]
    out = []
    for l in raw:
        try:
            q = json.loads(l.decode("utf-8"), object_pairs_hook=pairs)
            out.append(q if isinstance(q, dict) else None)
        except Exception:
            out.append(None)
    return out, raw, end


def spec(name):
    """名から、固定の表の設定"""
    a = name.split("_")
    kind, drop, n, pos = a[0], a[1], int(a[2]), a[3]
    st = int(a[4]) if len(a) == 5 else None
    inn = drop == "l"
    v = 100 if kind in ("P0m", "PSm") else 1
    wave = kind in ("W", "B")
    flow = kind == "B" or kind.startswith("P")
    heavy = 1000. if (kind.startswith("P") and drop == "h") else 1.
    light = heavy/1000.
    rL, rH = (light, heavy) if inn else (heavy, light)
    if v == 1:
        mo = mk = .01
    else:
        mo, mk = (.01, 1e-4) if inn else (1., .01)
    muL, muH = (mk, mo) if inn else (mo, mk)
    T = .375 if wave else 1.
    M = st or round(T*n*n/1.8)
    ten = 256 if (wave or kind.startswith("P")) else 64
    nc = 2*n//3
    wb = kind == "B" or (kind == "W" and drop == "h")      # wb980.py で流す走り（頭の notes に 3 つ）
    hy = ("Wh" if drop == "h" else "W") if kind == "W" else "B" if kind == "B" else "G7" if kind.startswith("P") else "SM"
    return dict(name=name, kind=kind, drop=drop, pos=pos, N=n, Nc=nc, M=M, T=T, tau=T/M, ten=ten, NTH=ten*nc, rL=rL, rH=rH, muL=muL, muH=muH, r=rH/rL, WL=rL/(rL + rH), R=.26, SGM=.1, theta=.08,
                center=[.5 + x/n for x in ICHI[pos]], U=[1.2, .6] if flow else [0., 0.], force=wave, load=wave, wave=wave, wb=wb, hy=hy, home=kind != "W")


class Ban:
    """流した版：台本の SHA-256 と、数の紙の hyou"""
    def __init__(s, ver, hidden):
        s.ok = bool(ver) and bool(re.fullmatch("[0-9a-f]{40}", ver))
        s.ver, s.hidden, s.memo, s.paths = ver, hidden, {}, []
        if s.ok:
            try:
                s.paths = tree(ver)
            except Exception:
                s.ok = False

    def sha(s, base):
        if base in HIDDEN:
            return s.hidden.get(base)
        if base not in s.memo:
            if base == "stop.py":
                c = [p for p in s.paths if p == "crest/step/setups/stop_tau_h4/stop.py"]
            else:
                c = [p for p in s.paths if p == DAI + base] or [p for p in s.paths if p.startswith("crest/step/") and p.rsplit("/", 1)[1] == base]
            s.memo[base] = hashlib.sha256(blob(s.ver, c[0])).hexdigest() if len(c) == 1 else None
        return s.memo[base]

    def hyou(s, k):
        """固定の表の SHA-256。版の数の紙の欄と合わなければ None"""
        ver, doc, kotei, key = HYOU[k]
        h = hashlib.sha256(blob(ver, doc)).hexdigest()
        return h if json.loads(blob(s.ver, kotei))["hyou"][key]["v"] == h else None


def head_ok(h, p, ban, path):
    if not (ban.ok and isinstance(h, dict) and set(h) == HEAD_KEYS):
        return False
    for k in ("name", "kind", "drop", "pos"):
        if h[k] != p[k]:
            return False
    for k in ("ten", "N", "Nc", "M", "NTH"):
        if type(h[k]) is not int or h[k] != p[k]:
            return False
    for k in ("T", "tau", "rL", "rH", "muL", "muH", "r", "WL", "R", "SGM", "theta"):
        if not close(h[k], p[k]):
            return False
    for k in ("center", "U"):
        if not (nums(h[k], 2) and all(math.isclose(a, b, rel_tol=1e-12) for a, b in zip(h[k], p[k]))):
            return False
    if not (h["kazu"] is None and h["kn"] is True and h["force"] is p["force"] and h["load"] is p["load"] and h["WT"] == "mass" and h["CQ"] == .01 and h["DEEP"] == 0):
        return False
    hy = ban.hyou(p["hy"])
    if hy is None or h["hyou"] != hy:
        return False
    if p["wb"]:
        want = dict(wb980={f: ban.sha(f) for f in ("wb980.py", "nami_omoi980.py", "kotei_wb980.json")})
        if None in want["wb980"].values() or h["notes"] != want:
            return False
    elif h["notes"] != {}:
        return False
    s = h["sha256"]
    if not (isinstance(s, dict) and set(s) == SHA_NAMES and all(ban.sha(k) is not None and ban.sha(k) == v for k, v in s.items())):
        return False
    with np.load(f"{path}/s_000.npz", allow_pickle=False) as z:
        return h["start_sha256"] == hashlib.sha256(np.asarray(z["c1"]).tobytes()).hexdigest()


def atama(L, p, ban, path):
    """項 1。(きれいか, 頭, 本の歩より前の行の数)"""
    heads = [i for i, q in enumerate(L) if q is not None and "head" in q]
    lin = [i for i, q in enumerate(L) if q is not None and "lines" in q]
    one = heads == [0] and lin == [1]
    two = heads == [0, 2] and lin == [1, 3] and p["name"] not in G7_DAN1 and L[0] == L[2] and L[1] == L[3]
    if not (one or two) or set(L[0]) != {"head"}:
        return False
    return head_ok(L[0]["head"], p, ban, path)


def ayumi(L, raw, end, p):
    """項 2"""
    if not end or any(q is None for q in L) or any(b'"died"' in l for l in raw):
        return False
    last, done = -1, 0
    for i, q in enumerate(L):
        if done:
            return False
        if "rec" in q:
            r = q["rec"]
            if set(q) != {"rec"} or not isinstance(r, dict) or type(r.get("k")) is not int or r["k"] != last + 1:
                return False
            last += 1
        elif "head" in q:
            if set(q) != {"head"} or last >= 0:
                return False
        elif "lines" in q:
            if set(q) != {"lines", "CQ"} or last >= 0:
                return False
        elif "resumed" in q:
            if set(q) != {"resumed"} or q["resumed"] != last or last < 0:
                return False
        elif "paused" in q:
            if set(q) != {"paused"} | END or q["paused"] != last:
                return False
        elif "done" in q:
            if set(q) != {"done"} | END or q["done"] is not True:
                return False
            done = 1
        else:
            return False
    return done == 1 and last == p["M"]


def rec_ok(r, p):
    k = r.get("k")
    if type(k) is not int:
        return False
    free = RATIO if p["kind"] == "W" else S0_RATIO if p["kind"] == "S0" else set()
    for key, v in r.items():
        if key in free and isinstance(v, float):
            continue
        if not finite(v):
            return False
    if not all(num(r.get(x)) for x in REC0 + (WAVE if p["wave"] else [])):
        return False
    if k == 0:
        return True
    if not all(num(r.get(x)) for x in STEP) or r["bad_w"] != 0:
        return False
    st, kn, es, sm = r.get("stop"), r.get("kn"), r.get("E_step"), r.get("smin_all")
    if not (isinstance(st, dict) and set(st) == STOP and all(num(st[x]) for x in ("curve", "solve", "theta", "map"))):
        return False
    u = p["U"] != [0., 0.] and not p["force"]
    want = set(KN) | {"ndof"} | (set(KN_U) | {"U"} if u else set())
    if not (isinstance(kn, dict) and set(kn) == want and all(num(kn[x]) for x in KN + (KN_U if u else [])) and nums(kn["ndof"], 2) and (not u or nums(kn["U"], 2))):
        return False
    if not (isinstance(es, dict) and all(num(es.get(x)) for x in ("before", "after", "visc"))):
        return False
    if not (isinstance(sm, list) and sm and all(map(num, sm))):
        return False
    c = r.get("cells")
    return isinstance(c, list) and len(c) == 2 and all(type(x) is int for x in c)


def katachi(v):
    """欄の組（入れ子の鍵も）"""
    return {k: katachi(x) for k, x in v.items()} if isinstance(v, dict) else None


def kiroku(L, raw, p, path):
    """項 3。cells の式は、読める状態の在る所で見る（状態の欠けは項 4）"""
    if any(q is None and re.search(rb"NaN|Infinity", l) for q, l in zip(L, raw)):
        return False
    R, seen = {}, False
    for q in L:
        if q is None:
            continue
        if "rec" in q:
            r = q["rec"]
            if not (isinstance(r, dict) and rec_ok(r, p)):
                return False
            R[r["k"]] = r
        elif "head" in q:
            if not (isinstance(q["head"], dict) and all(v is None or finite(v) for v in q["head"].values())):
                return False
        elif "lines" in q:
            u = p["tau"]/p["N"]**4
            want = dict(curve=min(1e-13*p["R"], .01*u), solve=.01*u, theta=.01*u/(math.sqrt(2*math.pi*p["R"])*2), map=min(8.9e-16, .01*u))
            d = q["lines"]
            if not (isinstance(d, dict) and set(d) == set(want) and all(close(d[k], want[k]) for k in want) and q.get("CQ") == .01):
                return False
            seen = True
        else:
            if not finite(q):
                return False
            if ("done" in q or "paused" in q) and not (all(num(q.get(x)) for x in ("secs", "cpu", "peak_GB")) and nums(q.get("E_next"), 2)):
                return False
    if not seen or set(R) != set(range(p["M"] + 1)):
        return False
    one = katachi(R[1])      # crest/step が作る欄は名を並べられないので、歩 1 からの組が同じ事を見る。歩 0 の欄は歩 1 にも在る
    if not set(R[0]) <= set(one) or any(katachi(R[k]) != one for k in range(2, p["M"] + 1)):
        return False
    N, prev, center = p["N"], np.zeros(2, int), None
    for k in range(p["M"] + 1):
        try:
            with np.load(f"{path}/s_{k:03d}.npz", allow_pickle=False) as z:
                c1, cells = np.asarray(z["c1"]), np.asarray(z["cells"])
            if cells.shape != (2,) or cells.dtype.kind != "i":
                raise ValueError
        except Exception:
            center = None
            if k:
                prev = np.array(R[k]["cells"])
            continue
        if k == 0:
            if cells.any():
                return False
        else:
            got = np.array(R[k]["cells"])
            if not np.array_equal(got, cells):
                return False
            if not p["home"]:
                if got.any():
                    return False
            elif center is not None:
                j = np.round((np.array([center.real, center.imag]) - .5)*N).astype(int)
                far = np.abs(j).max()
                moved = far >= N//8 and np.array_equal(got, prev + j)
                stayed = np.array_equal(got, prev) and far < N//8 + 2      # run980.shift が None の時は動かさない
                if not (moved or stayed):
                    return False
            prev = got
        center = c1.mean() if c1.size else None
    g, graw, gend = lines_of(path + "/gate.jsonl")
    if not (gend and all(q is not None and set(q) == GATE and finite(q) for q in g)):
        return False
    return [q["k"] for q in g] == [1, *range(10, p["M"] + 1, 10)]


def joutai(L, p, path):
    """項 4：走りが書く全部の状態"""
    M, Nc = p["M"], p["Nc"]
    want = {f"s_{k:03d}.npz": ("c1", "y1", "cells") for k in range(M + 1)}
    want.update({f"st_{k:03d}.npz": ("cm", "ym", "t") for k in range(1, M + 1)})
    if {f for f in os.listdir(path) if re.fullmatch(r"(s|st)_.*\.npz", f)} != set(want):
        return False
    ndof = {q["rec"].get("k"): q["rec"].get("kn", {}).get("ndof") for q in L if q is not None and isinstance(q.get("rec"), dict) and isinstance(q["rec"].get("kn", {}), dict)}
    for f, keys in want.items():
        with np.load(f"{path}/{f}", allow_pickle=False) as z:
            if set(z.files) != set(keys):
                return False
            a = {k: np.asarray(z[k]) for k in keys}
        k = int(f.split("_")[1].split(".")[0])
        for key, v in a.items():
            if key == "cells":
                if v.shape != (2,) or v.dtype.kind != "i":
                    return False
                continue
            if key == "t":  # 形（長さ・型）は字に無い。有限の数か、有限な数の配列
                if v.size == 0 or v.dtype.kind not in "fiuc" or not np.isfinite(v).all():
                    return False
                continue
            if v.ndim != 1 or v.size == 0 or v.dtype.kind not in "fc" or not np.isfinite(v).all():
                return False
            if key in ("c1", "cm") and v.size != Nc:
                return False
        d = ndof.get(k)
        if isinstance(d, list) and len(d) == 2:
            if (f.startswith("st_") and a["ym"].size != d[0]) or (not f.startswith("st_") and a["y1"].size != d[1]):
                return False
    return True


def miru(path, name, ban):
    """走り 1 本。外れた項の番号の集まり（空ならきれい）"""
    try:
        p = spec(name)
        if not os.path.isdir(path):
            return {1, 2, 3, 4}
        L, raw, end = lines_of(path + "/log")
    except Exception:
        out = {1, 2, 3}
        try:
            if not joutai([], spec(name), path):
                out.add(4)
        except Exception:
            out.add(4)
        return out
    bad = set()
    for no, f in ((1, lambda: atama(L, p, ban, path)), (2, lambda: ayumi(L, raw, end, p)), (3, lambda: kiroku(L, raw, p, path)), (4, lambda: joutai(L, p, path))):
        try:
            if not f():
                bad.add(no)
        except Exception:
            bad.add(no)
    return bad


def hajime(path):
    """項 6 で比べる物：s_000 の（始めの曲線 c1 の SHA-256, 始めの速度 y1）。読めないか、y1 が有限な実数の 1 列でなければ None"""
    try:
        with np.load(f"{path}/s_000.npz", allow_pickle=False) as z:
            c, y = np.asarray(z["c1"]), np.asarray(z["y1"])
        ok = y.ndim == 1 and y.size > 0 and y.dtype.kind == "f" and np.isfinite(y).all()
        return (hashlib.sha256(c.tobytes()).hexdigest(), y) if ok else None
    except Exception:
        return None


def onaji(p, q):
    """hajime の答え 2 つが同じか。y1 の SHA-256 が同じなら差は 0 なので、幅だけで見る。割る数は、2 本の max|y1| の小さい方（狭い側）"""
    (a, x), (b, y) = p, q
    if a != b or x.shape != y.shape:
        return False
    return bool(np.max(np.abs(x - y))/max(min(np.max(np.abs(x)), np.max(np.abs(y))), 1.) <= HABA)


def kou6(H):
    """項 6（重い滴の W だけ）。H：{走りの名: hajime の答え}。戻り：満たさない位置の走りの名（その位置の全部）。読めない走りの在る位置も満たさない"""
    g = {}
    for n in KUMI["Wh"]:
        p = spec(n)
        g.setdefault((p["drop"], p["N"], p["pos"]), []).append(n)
    dame = [v for v in g.values() if any(H.get(n) is None for n in v) or not all(onaji(H[a], H[b]) for a, b in itertools.combinations(v, 2))]
    return {n for v in dame for n in v}


def hyouji(name, bad, yuka=False):
    s = "きれい" if not bad else ",".join(map(str, ([5] if yuka else []) + sorted(bad)))
    tag = "床\t" if yuka else ""
    print(f"{name}\t{tag}{s}", flush=True)


def shas(x):
    o = {}
    for q in x or []:
        k, _, v = q.partition("=")
        if k not in HIDDEN or not re.fullmatch("[0-9a-f]{64}", v):
            raise SystemExit(2)
        o[k] = v
    return o


def main(argv=None):
    global REPO
    a = argparse.ArgumentParser()
    a.add_argument("--kumi", required=True, choices=sorted(KUMI))
    a.add_argument("--oki", required=True)
    a.add_argument("--ban", required=True)
    a.add_argument("--sha", action="append")
    a.add_argument("--yuka", action="append", metavar="名=その走りの置き場")
    a.add_argument("--yuka-ban")
    a.add_argument("--yuka-sha", action="append")
    a.add_argument("--repo", default=os.path.dirname(os.path.abspath(__file__)))
    o = a.parse_args(argv)
    yuka = [q.partition("=")[::2] for q in o.yuka or []]
    na = sorted(n for n, _ in yuka)
    if not (all(d for _, d in yuka) and (na in [[x] for x in S0_YUKA] if o.kumi == "Wh" else na == sorted(B_YUKA) if o.kumi == "B" else not na)):
        a.error("--yuka 名=置き場：Wh は S0_h_48_1 か S0_h_24_1 の 1 つ、B は P0_l_36_1 と P0_h_36_1、G7・Wl1 は無し")
    REPO = o.repo
    warnings.simplefilter("ignore")
    np.seterr(all="ignore")
    ban = Ban(o.ban, shas(o.sha))
    res, starts = {}, {}
    for n in KUMI[o.kumi]:
        path = f"{o.oki}/hon/{n}"
        res[n] = miru(path, n, ban)
        if o.kumi == "Wh":      # 同じ位置の 4 本は、始めの状態が同じ
            try:
                starts.setdefault(n.split("_")[3], {})[n] = lines_of(path + "/log")[0][0]["head"]["start_sha256"]
            except Exception:
                pass
    for g in starts.values():
        if len(set(map(str, g.values()))) > 1:
            for n in g:
                res[n].add(1)
    if o.kumi == "Wh":
        for n in kou6({n: hajime(f"{o.oki}/hon/{n}") for n in KUMI["Wh"]}):
            res[n].add(6)
    for n, bad in res.items():
        hyouji(n, bad)
    worst = any(res.values())
    if yuka:
        yb = Ban(o.yuka_ban, shas(o.yuka_sha if o.yuka_sha else o.sha))
        for n, path in yuka:
            bad = miru(path.rstrip("/"), n, yb)
            hyouji(n, bad, True)
            worst = worst or bool(bad)
    return 4 if worst else 0


if __name__ == "__main__":
    sys.exit(main())
