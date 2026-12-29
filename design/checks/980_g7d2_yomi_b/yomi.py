"""#980 G7（P・Pε・Pμ の 14 本、1 区間 256 点）の段 2 の読みの台本 b（段 1 の台本 b 1452ec50 に、走りの版の照らしを足した物）。
表：ea294080 の 980_LINES_G7_256.md（SHA-256 8c738eb8…）、元の表 1d153bfa の 980_LINES_G7.md、補い b8b83508 の 980_hosoku_G7.md。
  python yomi.py OUT --dan 1|2 -o 出力.json
OUT/hon/<走り>/{log, s_000.npz …}。--dan 1 は段 1 の 4 本だけを開く。--dan 2 は 14 本（両方の段の許しが要る）。
開く前に tools/ops/open_gate.require_open を呼ぶ（許しの行が main の now.md に無ければ、何も開かない）。
出力は JSON。走り 1 本の札（語）・線ごとの pass と worst・3.3 節の記録・紙の語。"""
import argparse, hashlib, json, math, os, re, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(HERE + "/../../..")
HYOU_SHA = "8c738eb8383bac42355b060465c7cc7af584dbc279668c63300b2e60e5d52bc7"
HYOU_VER = "ea294080186557580102c8af618acd27bfdeb43c"
VERSIONS = dict(moto="1d153bfaca16070163fccf5bc6de7ee43ab3f1e1", hosoku="b8b83508b60aec1d2f7e7b80d2c72a1eef043180", hyou=HYOU_VER, hyou_sha256=HYOU_SHA)
KUMI = {1: "980-G7-256-dan1", 2: "980-G7-256-dan2"}       # 組の名は、書いた時の main の now.md に無い。この台本が名指す
DAN = {1: ["P0_l_24_1", "PS_l_24_1", "PL_l_24_1", "PSe_l_24_1"],
       2: [f"{k}_{d}_36_1" for d in "hl" for k in ("P0", "PS", "PL")] + [f"{k}_{d}_36_1" for d in "lh" for k in ("P0m", "PSm")]}
STEPS = {24: 320, 36: 720}
TEN = 256
HAN_Y = "1ac5b3661cbaa6545c041132f07030537a9f6276"       # 走りが使う固定の版（P 統括 8182640099。Y の README：道具の走りから段 2 の終わりまで同じ木）
# 走りの頭の sha256 に入る 17 の file（Y の run980.py の files の式。頭の鍵は file の名だけ）
HAN_FILES = [f"design/checks/980_dai/{f}" for f in ("run980.py", "kotei980.json", "start145.py", "kotei980.py", "mondai980.py", "nami980.py", "kn980.py")] + \
    [f"crest/step/{f}" for f in ("fastA.py", "fastpy.py", "r3t.py", "r3o2.py", "r3r_d.py", "r2space.py", "r2move.py", "r3g.py", "theta.py", "setups/stop_tau_h4/stop.py")]
U = (1.2, 0.6)
U_ABS = math.hypot(*U)
GAMMA = 0.1
STOPS = ("curve", "solve", "theta", "map")
KN_LINE = ("before_U", "after_U", "work_s_U", "work_e_U", "n_pts", "n_curve", "sg", "mu", "dA")
LINE_KEYS = {"before_U", "after_U", "work_s_U", "work_e_U", "n_pts", "n_curve", "sg", "mu", "dA", "surf_U", "dumax_L", "dumax_H", "dsurf", "visc", "bad_w", *STOPS}
NONFIN = re.compile(r'"(\w+)": \[?(?:-?Infinity|NaN)')
NONFIN_END = re.compile(r'"E_next": \[[^,\]]*, *(?:-?Infinity|NaN)')      # 使うのは 2 つめだけ


def han_sha256(repo):
    """Y の commit の中身から作る {file の名: SHA-256}。作業の木は読まない。版が手元に無ければ例外"""
    return {os.path.basename(p): hashlib.sha256(subprocess.run(["git", "-C", repo, "show", f"{HAN_Y}:{p}"], capture_output=True, check=True).stdout).hexdigest() for p in HAN_FILES}


def han_check(head, want):
    """頭の sha256 と Y の違い：{file の名: [頭の値, Y の値]}。同じなら空"""
    have = head.get("sha256")
    if not isinstance(have, dict):
        return {"sha256": [None if have is None else repr(have), "頭に版の欄が要る"]}
    return {k: [have.get(k), want.get(k)] for k in sorted(set(have) | set(want)) if have.get(k) != want.get(k)}


def is_nashi(name):
    return name.split("_")[0] in ("P0", "P0m")


def nashi_of(name):
    k, d, n, p = name.split("_")
    return f"{'P0m' if k.endswith('m') else 'P0'}_{d}_{n}_{p}"


def num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def get(a, *path):
    for p in path:
        if not isinstance(a, dict) or p not in a:
            return None
        a = a[p]
    return a


def read_log(f):
    head, lines, recs, done, died, broken, nonfin, kire = None, None, [], None, None, 0, set(), []
    ho = {}          # 有限でない数の在る欄 -> 歩
    ev, hajime_ok, saigo_lines = [], None, None      # 頭・lines・歩の並び。1 行目が頭として読めたか（空の記録は None）
    for l in open(f, errors="replace").read().splitlines():
        if hajime_ok is None and l.strip():          # 空の行だけの記録は「空の記録」（NOT RUN）
            try:
                hajime_ok = isinstance(json.loads(l)["head"], dict)
            except Exception:
                hajime_ok = False
        if '{"died"' in l:
            died = died or "（訳の行が壊れている）"
        try:
            q = json.loads(l)
            assert isinstance(q, dict)
        except Exception:
            broken += 1
            sen = {k for k in NONFIN.findall(l) if k in LINE_KEYS} | ({"E_next"} if NONFIN_END.search(l) else set())
            nonfin |= sen
            m = re.search(r'"k": (\d+)', l)
            for q in sen:
                ho.setdefault(q, set()).add(int(m.group(1)) if m else "歩の読めない壊れた行")
            if not sen and ("NaN" in l or "Infinity" in l):
                kire.append(l)          # 欄の名が決まらないか、線に使わない欄
            if '{"died"' in l:
                try:
                    died = str(json.loads(l[l.index('{"died"'):]).get("why", ""))
                except Exception:
                    pass
            continue
        if "head" in q:
            head = q["head"] if isinstance(q["head"], dict) else None
            ev.append(("head", json.dumps(q, sort_keys=True), head))
        if "lines" in q:
            lines = q["lines"]
            ev.append(("lines", json.dumps(q, sort_keys=True), None))
        if "rec" in q:
            saigo_lines = lines
            ev.append(("rec", None, None))
            recs.append(q["rec"] if isinstance(q["rec"], dict) else {})
        if "done" in q:
            done = q
        if "died" in q:
            died = str(q.get("why", ""))
    # 線に使う欄の、有限でない数
    for a in recs:
        flat = dict(a)
        for w in ("kn", "E_step", "stop"):
            if isinstance(a.get(w), dict):
                flat.update(a[w])
        for q in [k for k in LINE_KEYS if num(flat.get(k)) and not math.isfinite(flat[k])]:
            nonfin.add(q)
            ho.setdefault(q, set()).add(a.get("k"))
    if done and isinstance(done.get("E_next"), list):
        if any(num(v) and not math.isfinite(v) for v in done["E_next"][1:2]):
            nonfin.add("E_next")
            ho.setdefault("E_next", set()).add("終わり")
    head, tsukutta, atama2 = atama_no_narabi(ev, head)
    if saigo_lines is not None:
        lines = saigo_lines          # 歩の記録を作った側の lines
    return dict(tsukutta=tsukutta, atama2=atama2, atama_yomenai=hajime_ok is False, head=head, lines=lines, rec=recs, done=done, died=died, broken=broken, nonfin=sorted(nonfin), kire=kire, nonfin_ho={q: sorted(v, key=str) for q, v in ho.items()})


def atama_no_narabi(ev, head):
    """(照らす頭, 歩の記録を作った頭の一覧, 2 本の頭が認める形でないか)。P 統括 8190009453 の 1・5"""
    heads, made, cur = [], [], None
    for kind, _, h in ev:
        if kind == "head":
            cur = len(heads)
            heads.append(h)
        elif kind == "rec" and cur is not None and cur not in made:
            made.append(cur)
    tsukutta = [heads[j] for j in made] or heads[-1:]
    if tsukutta:
        head = tsukutta[-1]
    H, Ls = [t for k, t, _ in ev if k == "head"], [t for k, t, _ in ev if k == "lines"]
    ng = False
    if len(H) > 1 or len(Ls) > 1:
        # 認める形：歩の記録より前に、中身の同じ（頭, lines）の組だけが並び、後に頭も lines も無い
        kinds = [k for k, _, _ in ev]
        n = kinds.index("rec") if "rec" in kinds else len(kinds)
        ng = not (kinds[:n] == ["head", "lines"] * (n // 2) and set(kinds[n:]) <= {"rec"} and len(set(H)) == 1 and len(set(Ls)) == 1)
    return head, [h for h in tsukutta if h is not None], ng


def jun_wa(v):
    """歩の順の足し算（P 統括 8190009453 の 2）。sum・fsum は丸めを補うので使わない"""
    s = 0.0
    for x in v:
        s += x
    return s


def by_k(L):
    o = {}
    for a in L["rec"]:
        if isinstance(a.get("k"), int):
            o.setdefault(a["k"], a)
    return o


def series(L, M):
    """E'(k)（k = 0..M）と K_n（n = 0..M-1）。欠ければ None の所がある"""
    R, E, K = by_k(L), [], []
    nx = get(L["done"], "E_next")
    for k in range(M + 1):
        a = R.get(k, {})
        s = a.get("surf_U")
        b = get(R.get(k + 1), "kn", "before_U") if k < M else (nx[1] if isinstance(nx, list) and len(nx) > 1 else None)
        E.append(b + s if num(b) and num(s) else None)
    for n in range(M):
        a = R.get(n + 1, {})
        kn = a.get("kn")
        v = [get(kn, q) for q in KN_LINE] + [a.get("dsurf"), get(a, "E_step", "visc")]
        if not all(map(num, v)):
            K.append(None)
            continue
        bU, aU, ws, we, npt, nc, sg, mu, dA, ds, vi = v
        K.append((bU + aU + abs(ds) + abs(vi)) * (npt + 2 * nc) * 2.0 ** -53 + (2 * abs(ws) + abs(we)) + abs(sg * mu * dA))
    return E, K


def head_table(name, prefix, M, ten=TEN):
    """頭の設定のうち、固定の表か流す版の固定の値が在る物（粘性・密度・格子・歩・流れ・形・外力・停止の線の係数・Θ）。kazu（試しの数。無いはず）は head_check で見る"""
    kind, drop, n, pos = name.split("_")
    n = int(n)
    nc = 2 * n // 3
    hi = kind.endswith("m")          # 粘性比 100
    rL, rH = (1e-3, 1.0) if drop == "l" else (1e3, 1.0)
    muL, muH = ((1e-4, 0.01) if drop == "l" else (1.0, 0.01)) if hi else (0.01, 0.01)
    return dict(name=prefix + name, kind=kind, drop=drop, pos=pos, N=n, Nc=nc, M=M, T=1.0, tau=1.0 / M, U=list(U), R=0.26, center=[0.5, 0.5],
                SGM=GAMMA, rL=rL, rH=rH, r=rH / rL, muL=muL, muH=muH, NTH=ten * nc, force=False, load=False, kn=True,
                theta=0.08, WT="mass", WL=rL / (rL + rH), CQ=0.01, DEEP=0)


def same(have, want):
    if isinstance(want, list):
        return isinstance(have, list) and len(have) == len(want) and all(map(same, have, want))
    if isinstance(want, (bool, str)):
        return type(have) is type(want) and have == want
    return num(have) and math.isclose(have, want, rel_tol=1e-9, abs_tol=0.0)


def head_check(h, name, prefix, M):
    """(表と違う欄, 無い欄)。ten・hyou は別（いつも先）"""
    if h is None:
        return [], []
    want = head_table(name, prefix, M)
    if h.get("ten") not in (None, TEN):
        del want["NTH"]          # ten の違いは札の順の 1 つめだけ。NTH で 2 重に数えない
    diff = [f"{k}={h[k]!r}（表は {v!r}）" for k, v in want.items() if h.get(k) is not None and not same(h[k], v)]
    if h.get("kazu") is not None:
        diff.append("kazu が在る（試しの数を重ねた走り）")
    absent = [k for k, v in dict(head_table(name, prefix, M), ten=TEN, hyou=HYOU_SHA).items() if h.get(k) is None]
    return diff, absent + ([] if "kazu" in h else ["kazu"])


def missing_fields(L, name, prefix, M, d):
    """行 1（欄が欠ける）。線と行に使う物と、頭の欄"""
    o = []
    R = L["rec"]
    if L["head"] is None:
        o.append("頭の行が無いか、壊れている")
    else:
        o += [f"頭の {k} が無い" for k in head_check(L["head"], name, prefix, M)[1]]
    if L["broken"]:
        o.append(f"壊れた行 {L['broken']} 本")
    if L["done"] is None:
        o.append("終わりの欄（done）が無い")
    elif not (isinstance(L["done"].get("E_next"), list) and len(L["done"]["E_next"]) > 1 and num(L["done"]["E_next"][1])):
        o.append("E_next が無い")
    if [a.get("k") for a in R] != list(range(M + 1)):
        o.append("歩の行が 0〜M の順に M + 1 本でない")
    if not (isinstance(L["lines"], dict) and all(num(L["lines"].get(q)) for q in STOPS)):
        o.append("停止の線（lines）が無い")
    if not all(num(a.get(k)) for a in R for k in ("surf_U", "dumax_L", "dumax_H")):
        o.append("欄が欠けた（surf_U・dumax）")
    if not all(all(num(get(a, "kn", k)) for k in KN_LINE) and num(a.get("dsurf")) and num(get(a, "E_step", "visc"))
               and all(num(get(a, "stop", q)) for q in STOPS) and num(a.get("bad_w")) for a in R[1:]):
        o.append("欄が欠けた（歩の kn・dsurf・E_step・stop・bad_w）")
    return o


def line15(L, M):
    lim, R = L["lines"] if isinstance(L["lines"], dict) else {}, L["rec"]
    over, bad, ratio = [], [], {q: None for q in STOPS}
    sorou = all(num(lim.get(q)) for q in STOPS) and all(num(a.get("bad_w")) and all(num(get(a, "stop", q)) for q in STOPS) for a in R[1:])
    for a in R[1:]:
        for q in STOPS:
            v = get(a, "stop", q)
            if num(v) and num(lim.get(q)):
                if not v <= lim[q]:
                    over.append((q, a.get("k")))
                r = v / lim[q]
                ratio[q] = r if ratio[q] is None else max(ratio[q], r)
        if num(a.get("bad_w")) and a["bad_w"] != 0:
            bad.append(a.get("k"))
    end = L["done"] is not None and [a.get("k") for a in R] == list(range(M + 1))
    return dict(sorou=bool(sorou), ok=bool(end and sorou and not over and not bad and L["died"] is None), owatta=end, stop_koeta=len({k for _, k in over}), stop_hajime=over[0] if over else None, stop_saidai_hi=ratio, soto_no_ten_no_ayumi=bad[:5])


def overs(L, name, M, E, K):
    """読めた行に在る超え：歩・欄・値（停止の線・外の点・線 12・13）"""
    lim = L["lines"] if isinstance(L["lines"], dict) else {}
    R, o = by_k(L), []
    for k in sorted(R):
        a = R[k]
        for q in STOPS:
            v = get(a, "stop", q)
            if k and num(v) and num(lim.get(q)) and v > lim[q]:
                o.append(dict(sen="停止の線", k=k, ran="stop." + q, atai=v, kagiri=lim[q]))
        if k and num(a.get("bad_w")) and a["bad_w"] != 0:
            o.append(dict(sen="外の点", k=k, ran="bad_w", atai=a["bad_w"], kagiri=0))
        if is_nashi(name):
            for q in ("dumax_L", "dumax_H"):
                if num(a.get(q)) and a[q] / U_ABS > 1e-9:
                    o.append(dict(sen="13", k=k, ran=q, atai=a[q] / U_ABS, kagiri=1e-9))
    if not is_nashi(name) and E[0] is not None:
        acc, kake = 0.0, False
        for k in range(M + 1):
            if E[k] is not None and E[k] > 1.001 * E[0] + acc:
                o.append(dict(sen="12", k=k, ran="E'", atai=E[k], kagiri=1.001 * E[0] + acc, K_n_no_kake=kake))      # 欠けが在れば右辺は下の見積もり
            if k == M:
                break
            if K[k] is None or not math.isfinite(K[k]):
                kake = True
            else:
                acc += K[k]
    return o


def state_check(dk, d, L, M):
    """走り 1 本の中の状態：(有限でない数の在る歩, 記録と cells が合わない・読めない所)。走りの間の cells の違いは見ない"""
    R, nonfin, miss = by_k(L), [], []
    for k in range(M + 1):
        f = f"{d}/s_{k:03d}.npz"
        if not os.path.isfile(f):
            continue          # 本数の欠けは別に数える
        fin, cells = dk.state(f)
        if fin is None:
            miss.append(f"状態 s_{k:03d} が読めないか、欄が無い")
            continue
        if not fin:
            nonfin.append(k)
        rc = R.get(k, {}).get("cells")
        if rc is None:
            if k:
                miss.append(f"歩 {k} の記録に cells が無い")
        elif not (isinstance(rc, list) and cells == rc):
            miss.append(f"歩 {k} の記録の cells と状態の cells が合わない")
    return nonfin, miss[:5]


def top(v):
    """(最大, その添字)"""
    k = max(range(len(v)), key=v.__getitem__)
    return v[k], k


def records_common(L, M):
    """3.3 節：残りの和（前の表 f3e581bf の 1.3 節の e_n）"""
    h, R, miss = L["head"], L["rec"], []
    total = 0.0
    try:
        for a in R[1:]:
            k = a["kn"]
            g = math.sqrt(max(h["rL"], h["rH"]) * max(a["E_step"]["visc"], 0.0) / (h["tau"] * min(h["muL"], h["muH"])))
            total += 2 * k["dual_s"] + k["dual_e"] + g * (a["stop"]["theta"] + a["stop"]["map"])
        assert math.isfinite(total)
    except Exception:
        total = None
        miss.append("残りの和")
    return dict(nokori_no_wa=total), miss


def over_zero(v, by):
    return v / by if by > 0 else "割れない"


def records_perturbed(L, M, E, K, P0):
    """減り・戻り・継ぎ目の和・点ごとの速度の差"""
    h, R, miss, o = L["head"], L["rec"], [], {}
    tau = 1.0 / M
    pts = [0, M // 4, M // 2, 3 * M // 4, M]
    low = min(range(M + 1), key=E.__getitem__)
    o["heri"] = dict(jikoku={str(k * tau): over_zero(E[k], E[0]) for k in pts}, saishou=over_zero(E[low], E[0]), saishou_jikoku=low * tau, E_saishou=E[low])
    acc, F = 0.0, []
    for k in range(M + 1):
        F.append(E[k] - acc)          # E'(k) - sum_{n<k} K_n
        if k < M:
            acc += K[k]
    best, jlow = None, 0
    for k in range(1, M + 1):
        if F[k - 1] < F[jlow]:
            jlow = k - 1
        v = F[k] - F[jlow]
        if best is None or v > best[0]:
            best = (v, jlow, k)
    v, j, k = best
    o["modori"] = dict(sa=v, j=j, k=k, wari_E0=over_zero(v, E[0]), wari_Ej=over_zero(v, E[j]))
    try:
        s = []
        for j in range(1, M + 1):
            a = R[j]["kn"]
            if j < M:
                b = R[j + 1]["kn"]
                s.append(b["before_U"] - a["after_U"] + a["sg"] * (b["L0"] - a["L1"]))
            else:
                s.append(L["done"]["E_next"][1] - a["after_U"])
        total, plus = math.fsum(s), math.fsum(x for x in s if x > 0)
        assert math.isfinite(total) and math.isfinite(plus)
        o["tsugime"] = dict(wa=total, sei_no_wa=plus, wa_wari_E0=over_zero(total, E[0]), sei_wari_E0=over_zero(plus, E[0]))
    except Exception:
        miss.append("継ぎ目の和")
    du = [max(a["dumax_L"], a["dumax_H"]) for a in R]
    v, k = top(du)
    base = None
    if P0 is not None:
        base = [max(a["dumax_L"], a["dumax_H"]) if all(num(a.get(q)) and math.isfinite(a[q]) for q in ("dumax_L", "dumax_H")) else None for a in P0["rec"]]      # 無しの走りの欠けは None
    o["sokudo_no_sa"] = dict(hajime=du[0], saidai=v, saidai_jikoku=k * tau, P0_hajime=base[0] if base else None, P0_saidai_no_jikoku=base[k] if base else None)
    return o, miss


def states(d, M):
    f = [f"{d}/s_{k:03d}.npz" for k in range(M + 1)]
    return f if all(os.path.isfile(x) for x in f) else None


def record_D(dk, d, d0, M, n, drop):
    """D(t)/D(0)。出せなければ (None, 訳)"""
    import dkyoku
    a, b = states(d0, M), states(d, M)
    if a is None or b is None:
        return None, "状態のファイルが M + 1 本そろわない"
    try:
        v = [dk.one(x, y, n, drop) for x, y in zip(a, b)]
    except (dkyoku.Yuugen, dkyoku.Dame) as e:
        return None, str(e)
    except Exception as e:
        return None, "D が出せない：" + type(e).__name__ + ": " + str(e)[:200]
    D = [q["D"] for q in v]
    if not all(map(math.isfinite, D)):
        return None, "D に有限でない数"
    m, k = top(D)
    return dict(D0=D[0], saidai_D=m, saidai_jikoku=k / M, saidai_wari_D0=over_zero(m, D[0]), D=D,
                men_0=v[0]["D_men"], sen_0=v[0]["D_sen"], du_saidai=max(q["du_max"] for q in v)), None


def motion(d, M):
    """滴の動き mean(c1).real + cells[0]/N - .5（終わりの状態）"""
    try:
        a = np.load(f"{d}/s_{M:03d}.npz")
        c, cl = a["c1"], a["cells"]
        if not all(np.isfinite(a[q]).all() for q in ("c1", "y1", "cells")):
            return None, True
        v = float(c.mean().real + cl[0] / (3 * len(c) // 2) - 0.5)
        return (v, False) if math.isfinite(v) else (None, True)
    except Exception:
        return None, False


def one_run(out, name, prefix, dk, prior):
    """走り 1 本。prior：無しの走りの結果（乱れつきの走りに渡す）"""
    n = int(name.split("_")[2])
    M, d = STEPS[n], f"{out}/hon/{prefix}{name}"
    res = dict(fuda=None, gyou=None, wake=[], sen={}, kiroku={}, atai={}, koe=[], settei=[], kowareta_no_ji=[], hajimenai=False, atama_yomenai=False, atama2=False)
    keep = dict(E=None, ok_hikaku=False, L=None, d=d)

    def fin(word, row, why):
        res.update(fuda=word, gyou=row, hajimenai=bool(word == "FAIL" or (word in ("NOT RUN", "INVALID") and res["koe"])))
        if word in ("NOT RUN", "INVALID") and keep["L"] is not None:
            res["kowareta_no_ji"] = keep["L"]["kire"]
        res["wake"] += why
        return res, keep

    if not os.path.isfile(d + "/log"):
        return fin("NOT RUN", "NOT RUN", ["記録が無い"])
    try:
        L = read_log(d + "/log")
    except Exception as e:
        return fin("INVALID", 1, ["記録が読めない：" + type(e).__name__])
    keep["L"] = L
    h = L["head"]
    res["atama_yomenai"], res["atama2"] = L["atama_yomenai"], L["atama2"]
    res["settei"] = list(dict.fromkeys(x for q in L["tsukutta"] for x in head_check(q, name, prefix, M)[0]))
    yomenai_ji = ["頭の 1 行目が読めない"] if res["atama_yomenai"] else []
    atama2_ji = ["頭・lines が 2 本以上で、同じ中身が歩の記録の前に並ぶ形でない"] if res["atama2"] else []
    miss = missing_fields(L, name, prefix, M, d)
    E, K = series(L, M)
    res["koe"] = overs(L, name, M, E, K)
    for q in L["tsukutta"]:
        if q.get("ten") not in (None, TEN) or q.get("hyou") not in (None, HYOU_SHA):
            h = q
    if h is not None and (h.get("ten") not in (None, TEN) or h.get("hyou") not in (None, HYOU_SHA)):
        extra = (["記録に died が在る"] if L["died"] is not None else []) + (["線の欄に有限でない数"] if L["nonfin"] else []) + yomenai_ji + atama2_ji
        return fin("INVALID", "頭", [f"頭の ten・hyou がこの紙と違う（ten={h.get('ten')!r}）。P 統括へ"] + extra)
    res["sen"]["15"] = line15(L, M)
    full_E, full_K = all(v is not None and math.isfinite(v) for v in E), all(v is not None and math.isfinite(v) for v in K)
    # 線 12・13 は、出せる分だけでも並べる
    if full_E:
        res["atai"]["E"] = E
        res["atai"]["E0"] = E[0]
    if full_K:
        res["atai"]["sumK"] = jun_wa(K)
    R = L["rec"]
    du = [max(a["dumax_L"], a["dumax_H"]) / U_ABS for a in R if num(a.get("dumax_L")) and num(a.get("dumax_H"))]
    if is_nashi(name):
        if du:
            w, k = top(du)
            sorou = len(du) == M + 1 and all(map(math.isfinite, du))
            res["sen"]["13"] = dict(ok=bool(all(x <= 1e-9 for x in du)) if sorou else None, worst=w, k=k, sen=1e-9)
    else:
        acc, w, where, ok = 0.0, None, None, True
        for k in range(M + 1):
            if E[k] is None or E[0] is None or acc is None:
                ok = None          # そろわない：内とも外とも言わない（超えは koe に出る）
                break
            rhs = 1.001 * E[0] + acc
            if not (math.isfinite(rhs) and math.isfinite(E[k])):
                ok = None          # 有限でない数の先は、線 12 の内とも外とも言わない
                break
            if not E[k] <= rhs:
                ok = False
            exc = E[k] - rhs
            if w is None or exc > w:
                w, where = exc, k
            if k < M:
                acc = acc + K[k] if K[k] is not None else None
        if w is not None:
            res["sen"]["12"] = dict(ok=ok, worst_koe=w, worst_koe_wari_E0=over_zero(w, E[0]), k=where)
    # P 統括 8190009453 の 3：頭の 1 行目が読めず died が無ければ INVALID（G7 の語は group_word で付けない）
    if res["atama_yomenai"] and L["died"] is None:
        return fin("INVALID", 1, yomenai_ji + (["線の欄に有限でない数（" + "、".join(L["nonfin"]) + "）"] if L["nonfin"] else []) + atama2_ji + settei_ji(res) + miss)
    if L["died"] is not None or L["nonfin"]:
        why = (["died：" + L["died"]] if L["died"] is not None else []) + (["有限でない数が出た（走り " + name + "）：" + "、".join(f"欄 {q}・歩 {L['nonfin_ho'].get(q, [])[:5]}" for q in L["nonfin"])] if L["nonfin"] else [])
        # 無しの走りは、FAIL でも、終わっていて 𝓔′ がそろえば比べに使う（行 3 と D。元の表の 1 節は「流れていない・終わっていない時」）
        if (is_nashi(name) and L["died"] is None and L["done"] is not None and not L["broken"] and not res["settei"] and not res["atama2"] and not res["atama_yomenai"] and full_E
                and [a.get("k") for a in R] == list(range(M + 1))
                and not state_check(dk, d, L, M)[1]):
            keep.update(E=E, ok_hikaku=True)
        return fin("FAIL", 2, why + ["この組で壊れた"] + yomenai_ji + atama2_ji + settei_ji(res))
    if res["settei"]:
        return fin("INVALID", "設定", settei_ji(res) + atama2_ji + miss)
    if res["atama2"]:
        return fin("INVALID", 1, atama2_ji + miss + (["読めた超えが在る（koe）"] if res["koe"] else []))
    if L["done"] is None:
        return fin("NOT RUN", "NOT RUN", ["done も died も無い（切れた：メモリ・時間・人。訳は記録から分からない）"] + (["読めた行に超えが在る（koe。P 統括へ）"] if res["koe"] else []))
    # 状態・記録
    mv, mv_bad = motion(d, M)          # 状態は線に使う欄ではない：有限でなければ欠け
    if mv_bad:
        miss.append("終わりの状態に有限でない数")
    elif mv is None:
        miss.append("終わりの状態（s_M）が無いか読めない")
    st = states(d, M)
    if st is None:
        miss.append("状態のファイルが M + 1 本そろわない")
    nonfin, m = state_check(dk, d, L, M)
    if nonfin:
        miss.append(f"状態に有限でない数（歩 {nonfin[:5]}）")
    miss += m
    cells_ng = bool(m)
    P0 = None
    if not is_nashi(name):
        P0 = prior.get(nashi_of(name))
        if P0 is None or not P0["ok_hikaku"]:
            miss.append(f"比べる無しの走り {nashi_of(name)} が無い・終わっていない・比べられない")
    if not miss:
        rec, m = records_common(L, M)
        res["kiroku"].update(rec)
        miss += m
        if not is_nashi(name):
            rec, m = records_perturbed(L, M, E, K, P0["L"])
            res["kiroku"].update(rec)
            miss += m
            drop = name.split("_")[1]
            D, why = record_D(dk, d, P0["d"], M, n, drop)
            if D is None:
                miss.append("D(t) の記録が欠ける：" + why)
            else:
                res["kiroku"]["D"] = D
        else:
            res["kiroku"].update({k: "当てない" for k in ("heri", "modori", "tsugime", "D")})
    res["kiroku"]["cells_owari"] = R[-1].get("cells") if R else None
    keep["E"] = E if full_E else None
    keep["ok_hikaku"] = bool(not cells_ng and not L["broken"] and full_E and L["done"] is not None and [a.get("k") for a in R] == list(range(M + 1)))
    if miss:
        return fin("INVALID", 1, miss + (["読めた超えが在る（koe）"] if res["koe"] else []))
    if not res["sen"]["15"]["ok"]:
        s = res["sen"]["15"]
        return fin("FAIL", 2, [f"線 15 の外（停止の線を超えた歩 {s['stop_koeta']}、外の点の歩 {s['soto_no_ten_no_ayumi']}）", "この組で壊れた"])
    # 行 3
    g3 = dict(dou=mv, yokogitta=bool(mv >= 1))
    why3 = [] if mv >= 1 else [f"滴が箱を 1 回横切っていない（動き {mv:.6g}）"]
    if not is_nashi(name):
        base = max(abs(v) for v in P0["E"])
        g3.update(E0=E[0], nashi_saidai=base, bai=over_zero(E[0], base))
        if E[0] < 1000 * base:
            why3.append("𝓔′(0) が、無しの走りの最大の 1000 倍より小さい")
    g3["ok"] = not why3
    res["sen"]["行3"] = g3
    g4 = None
    if not is_nashi(name):
        s = jun_wa(K)
        g4 = not s > E[0] / 10000
        res["sen"]["行4"] = dict(ok=g4, sumK=s, sen=E[0] / 10000, hi=over_zero(s, E[0] / 10000) if E[0] > 0 else "割れない")
    last = range(3 * M // 4, M)
    up = bool(E[M] > E[0] and all(E[k + 1] - E[k] > 0 for k in last))
    res["sen"]["行6"] = dict(ataru=up, owari_hiku_hajime=E[M] - E[0])
    if why3:
        return fin("試しにならない", 3, why3)
    if g4 is False:
        return fin("読めない", 4, ["ΣK_n > 𝓔′(0)/10000"])
    out5 = [f"線 {q}（k={res['sen'][q]['k']}）" for q in ("12", "13") if q in res["sen"] and not res["sen"][q]["ok"]]
    if out5:
        return fin("FAIL", 5, out5)
    if up:
        return fin("条件付き", 6, ["時刻 1 までは線の内。終わりで増える向きで、先は言えない"])
    return fin("達成済み", 7, ["短い時間の頑健性を、基本版の範囲で"])


def settei_ji(res):
    return ["頭の設定が表と違う（P 統括へ）：" + "、".join(res["settei"])] if res["settei"] else []


def group_word(runs, dans, han_chigai):
    """4.3 節と ea294080 の末の節。B は流れていない（NOT RUN）"""
    w = {n: r["fuda"] for n, r in runs.items()}
    fail = [n for n, x in w.items() if x == "FAIL"]
    held = {n: x for n, x in w.items() if x in ("INVALID", "試しにならない", "読めない", "NOT RUN")}
    o = dict(G7="未達" if fail else "判定不能", FAIL=fail, gyou2=[n for n in fail if runs[n]["gyou"] == 2], hoka=held,
             P_toukatsu_e=[n for n, r in runs.items() if r["gyou"] == "頭"], bun=[])
    settei = {n: r["settei"] for n, r in runs.items() if r["settei"]}
    koe = [n for n, r in runs.items() if r["fuda"] in ("NOT RUN", "INVALID") and r["koe"]]
    o.update(settei_no_chigai=settei, koe_no_aru_NOT_RUN_INVALID=koe, han_no_chigai=han_chigai)
    ji = [n for n, r in runs.items() if r["kowareta_no_ji"]]
    o.update(atarashiku_hajimenai=any(r["hajimenai"] for r in runs.values()), kowareta_gyou_no_ji_no_aru_hashiri=ji)
    yomenai = [n for n, r in runs.items() if r["atama_yomenai"]]
    tomeru_go = [n for n in yomenai if runs[n]["fuda"] != "FAIL"]
    atama2 = [n for n, r in runs.items() if r["atama2"]]
    o.update(atama_yomenai=yomenai, atama2=atama2)
    if yomenai:
        o["bun"].append("頭の 1 行目が読めない走りが在る（P 統括へ）：" + "・".join(yomenai))
    if atama2:
        o["bun"].append("頭が 2 本以上で認める形でない走りが在る（札は INVALID か FAIL。P 統括へ）：" + "・".join(atama2))
    for n in [*han_chigai, *yomenai, *atama2, *settei, *koe, *ji]:
        if n not in o["P_toukatsu_e"]:
            o["P_toukatsu_e"].append(n)
    if ji:
        o["bun"].append("壊れた行に、欄の決まらないか線に使わない有限でない数が在る。行の字（kowareta_no_ji）を P 統括へ：" + "・".join(ji))
    if koe:
        o["bun"].append("NOT RUN・INVALID の走りに読めた超えが在る。残りを新しく始めず P 統括へ（流れている物は続ける）：" + "・".join(koe))
    if settei:
        o["G7"] = "付けない（P 統括の 1 行まで）"
        o["bun"].append("頭の設定が表と違う走りが在る。G7 の組の語を付けない：" + "・".join(settei))
    if tomeru_go:
        o["G7"] = ATAMA_GO
        o["bun"].append("頭が読めず died の無い走りが在る。G7 の組の語を付けず P 統括へ：" + "・".join(tomeru_go))
    if han_chigai:
        o["G7"] = HAN_GO
        o["bun"].append("走りの版（頭の sha256）が Y と違う走りが在る。多数決はしない。G7 の組の語を付けず P 統括へ（走りごとの SHA と線の内外を並べる）：" + "・".join(han_chigai))
    if settei or han_chigai or tomeru_go:
        pass
    elif fail:
        o["bun"].append("FAIL が在るので、B を待たずに G7 は「未達」。残りを（流れている物も）止める")
    elif dans != [1, 2]:
        o["bun"].append("段 2 の 10 本を読んでいない。G7 の 14 本の語は付かない")
    elif not held:
        o["bun"].append("P・Pε・Pμ の 14 本は、全部線の内")
        o["bun"].append("B の 2 本が流れていないので、G7 は「判定不能」")
    else:
        o["bun"].append("14 本に INVALID・試しにならない・読めない・NOT RUN が在る。B も流れていない")
    if any(x == "条件付き" for x in w.values()):
        o["bun"].append("時刻 1 までは線の内。終わりで増える向きで、先は言えない：" + "・".join(n for n, x in w.items() if x == "条件付き"))
    return o


HAN_GO = "付けない（走りの版。P 統括へ）"
ATAMA_GO = "付けない（頭が読めない。P 統括へ）"


def yomu(out, dan, gate, prefix="", dk=None, repo=REPO):
    """gate(表の版, 組)：許しが無ければ例外（何も開かない）。dan = 1 は段 1 だけ、2 は両方の段"""
    assert dan in (1, 2)
    dans = [1] if dan == 1 else [1, 2]
    permits = {str(k): gate(HYOU_VER, KUMI[k]) for k in dans}
    if dk is None:
        sys.path.insert(0, HERE)
        import dkyoku
        dk = dkyoku.Dkyoku(repo)
    names = [n for k in dans for n in DAN[k]]
    want = han_sha256(repo)
    runs, prior, heads, tsukutta = {}, {}, {}, {}
    for name in sorted(names, key=lambda x: not is_nashi(x)):
        r, keep = one_run(out, name, prefix, dk, prior)
        runs[name] = r
        heads[name] = (keep["L"] or {}).get("head")
        tsukutta[name] = (keep["L"] or {}).get("tsukutta", [])
        if is_nashi(name):
            h = (keep["L"] or {}).get("head")
            keep["ok_hikaku"] = keep["ok_hikaku"] and r["gyou"] not in ("頭", "設定", "NOT RUN") and h is not None
            prior[name] = keep
    runs = {n: runs[n] for n in names}
    # 版は、歩の記録を作った側の頭を Y と照らす。読める頭が無い走りは照らせない（atama_yomenai に名が出る）
    chigai = {}
    for n in names:
        for q in tsukutta[n]:
            d = han_check(q, want)
            if d:
                chigai.setdefault(n, {}).update(d)
    word = group_word(runs, dans, chigai)
    sha = {n: (h or {}).get("sha256") for n, h in heads.items()}
    cells = [n for n, r in runs.items() if r["kiroku"].get("cells_owari") not in (None, [0, 0])]
    return dict(han=dict(VERSIONS, Y=HAN_Y, Y_sha256=want), dan=dan, yurushi=permits, hashiri=runs, hashiri_sha256=sha, kami_no_go=word, cells_ga_0_de_nai=cells,
                soeru_ji="元の表 1d153bfa の 4.4 節の 1〜9 と、ea294080 の 2 節が足す 4 つの字を添える")


def clean(v):
    if isinstance(v, dict):
        return {k: clean(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [clean(x) for x in v]
    if isinstance(v, (np.generic,)):
        v = v.item()
    if isinstance(v, float) and not math.isfinite(v):
        return repr(v)
    return v


def main():
    p = argparse.ArgumentParser()
    p.add_argument("out")
    p.add_argument("--dan", type=int, required=True, choices=(1, 2))
    p.add_argument("-o", required=True)
    o = p.parse_args()
    sys.path.insert(0, REPO)
    from tools.ops.open_gate import require_open
    res = yomu(o.out, o.dan, require_open)
    with open(o.o, "w") as f:
        json.dump(clean(res), f, ensure_ascii=False, indent=1, allow_nan=False)
    print("written", o.o)          # 値は画面に出さない


if __name__ == "__main__":
    main()
