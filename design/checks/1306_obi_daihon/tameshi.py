"""katachi.md の形を全部試す。形の番号ごとに「外れ 0」／「外れ」を出し、外れが在れば終了 1。走りの状態は使わない。
作った状態は、問題と別の円（半径 .22、中心 (.47, .53)、格子 16、係数 20、歩 3）で、この台本の置き場の下の一時の場所に作り、終わりに消す。
X1・X2 は katachi.md に無い追加（①と③の道が通るか）。"""
import os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import yomi as Y                                          # numpy より先に読む（スレッドを 1 にする）
import contextlib, copy, hashlib, io, json, math, tempfile, time, traceback
import numpy as np

NAN, INF = float("nan"), float("inf")
N0, NC0, M0, R0, CT0, RHO0 = 16, 20, 3, 0.22, (0.47, 0.53), 100.0
RESULT = {}
ORDER = ([f"A{i}" for i in range(1, 11)] + [f"B{i}" for i in range(1, 6)] + [f"C{i}" for i in range(1, 9)]
         + [f"D{i}" for i in range(1, 13)] + [f"E{i}" for i in range(1, 9)] + [f"F{i}" for i in range(1, 6)]
         + [f"G{i}" for i in range(1, 5)] + ["X1", "X2"])


def katachi(name):
    def deco(fn):
        assert name not in RESULT and name in ORDER
        RESULT[name] = fn
        return fn
    return deco


def need(cond, what):
    if not cond:
        raise AssertionError(what)


def stops(fn, word=None):
    try:
        fn()
    except SystemExit as e:
        return word is None or word in str(e)
    return False


def close(a, b, tol=1e-12):
    return a is not None and abs(a - b) <= tol


# ---------- 語 ----------
def mk(m=0.0, c=0.0):
    return {f: [m]*3 for f in Y.TARGETS}, {f: [c]*2 for f in Y.TARGETS}


def word(main, conf):
    return Y.phase_word(main, conf)


@katachi("A1")
def _():
    need(word(*mk(0, 0)) == (Y.W_NO, []), "全部 0")


@katachi("A2")
def _():
    need(word(*mk(0.25, 0.5))[0] == Y.W_NO, "境")


@katachi("A3")
def _():
    need(word(*mk(0.75, 0.5))[0] == Y.W_YES, "境")


@katachi("A4")
def _():
    need(word(*mk(-0.3, 0))[0] == Y.W_NO and word(*mk(1.4, 1))[0] == Y.W_YES, "範囲の外の値")


@katachi("A5")
def _():
    for f in Y.TARGETS:
        for i in range(3):
            m, c = mk(0, 0)
            m[f][i] = 0.2501
            need(word(m, c)[0] == Y.W_UNREAD, f"{f} {i}")


@katachi("A6")
def _():
    m, c = mk(0, 0)
    for f in Y.TARGETS:
        m[f][2] = 1.0
    w, why = word(m, c)
    need(w == Y.W_UNREAD and Y.R_WIDTH in why and Y.R_TARGET not in why, why)


@katachi("A7")
def _():
    for other in ("ep", "em"):
        m, c = mk(0, 0)
        m[other] = [1.0]*3
        w, why = word(m, c)
        need(w == Y.W_UNREAD and Y.R_TARGET in why and Y.R_WIDTH not in why, why)


@katachi("A8")
def _():
    for main, ok, bad in ((0.0, 0.0, 0.501), (1.0, 1.0, 0.499)):
        for f in Y.TARGETS:
            for i in range(2):
                m, c = mk(main, ok)
                c[f][i] = bad
                need(word(m, c) == (Y.W_UNREAD, [Y.R_GRID]), f"{f} {i}")


@katachi("A9")
def _():
    need(word(*mk(0.5, 0.5)) == (Y.W_UNREAD, [Y.R_MID]), "中間")


@katachi("A10")
def _():
    for bad in (NAN, INF, -INF, None):
        for base in (0.0, 1.0):
            for f in Y.TARGETS:
                for i in range(5):
                    m, c = mk(base, base)
                    if i < 3:
                        m[f][i] = bad
                    else:
                        c[f][i - 3] = bad
                    need(word(m, c)[0] == Y.W_UNREAD, f"{bad} {f} {i}")


# ---------- 傾き ----------
A3 = (0.56, 0.45, 0.37)


def pg(a, k, grids=Y.GRIDS):
    return {n: ([a[i]]*3, [k[i]]*3) for i, n in enumerate(Y.GRIDS) if n in grids}


@katachi("B1")
def _():
    main, conf = Y.slopes3(pg(A3, (1.3, 1.3, 1.3)))
    need(all(close(v, 0) for v in main + conf), (main, conf))


@katachi("B2")
def _():
    main, conf = Y.slopes3(pg(A3, tuple(0.4/a for a in A3)))
    need(all(close(v, 1) for v in main + conf), (main, conf))


@katachi("B3")
def _():
    k = tuple(a**-0.5 for a in A3)
    main, conf = Y.slopes3(pg(A3, k))
    need(all(close(v, 0.5) for v in main + conf), (main, conf))
    wrong = math.log(k[2]/k[0])/math.log(60/36)
    need(abs(wrong - 0.5) > 0.05, "h の比で割る式と見分けが付かない")


@katachi("B4")
def _():
    need(Y.slope(0.4, 1.0, 0.4, 2.0) is None, "a が等しい")
    area = [1.0, 0.4, 0.5, 0.6, 0.6, 0.5, 0.4]
    zb = [1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0]
    rho, a, k = Y.kappa(zb, area, 1)
    need(Y.slope(0.5, 1.0, a, k) is None, "B = 0")
    need(Y.kappa([0.0]*7, area, 1)[2] is None, "A = 0")
    need(word(*mk(None, None))[0] == Y.W_UNREAD, "傾きなし")


@katachi("B5")
def _():
    main, conf = Y.slopes3(pg((0.5, 0.4, 0.3), (1.0, 2.0, 8.0)))
    need(all(close(v, math.log(8)/math.log(0.5/0.3)) for v in main), main)
    need(close(conf[0], math.log(2)/math.log(0.5/0.4)) and close(conf[1], math.log(4)/math.log(0.4/0.3)), conf)


# ---------- 帯と和 ----------
@katachi("C1")
def _():
    for m, j in zip(Y.band_masks([(8, 8)], 17), Y.JS):
        need(m.sum() == (2*j + 1)**2, int(m.sum()))


@katachi("C2")
def _():
    for m, j in zip(Y.band_masks([(0, 0)], 17), Y.JS):
        need(m.sum() == (2*j + 1)**2 and m[16, 16] and m[j, 17 - j] and not m[j + 1, 0], int(m.sum()))


@katachi("C3")
def _():
    for m, j in zip(Y.band_masks([(8, 8), (9, 8)], 17), Y.JS):
        need(m.sum() == (2*j + 2)*(2*j + 1), int(m.sum()))


@katachi("C4")
def _():
    masks = Y.band_masks([], 16)
    need(all(m.sum() == 0 for m in masks), "空でない")
    x, w = np.linspace(0.05, 0.95, 10), np.ones(10)
    area = Y.sums7(w, w, Y.in_bands(masks, x, x, 16))
    rho, a, k = Y.kappa(area, area, 1)
    need(k is None, k)
    need(word(*mk(Y.slope(a, k, a, k), 0.0))[0] == Y.W_UNREAD, "読めた")


@katachi("C6")
def _():
    v = Y.time_sum([[2, 1, 1, 1, 1, 1, 1], [10, 1, 1, 1, 9, 9, 9]], 0.5)
    rho = Y.kappa(v, v, 1)[0]
    need(close(rho, 2/12), rho)
    s = Y.time_sum([[1, 1, 0, 0, 0, 1, 1], [4, 1, 0, 0, 3, 4, 4]], 0.5)
    ar = Y.time_sum([[2, 1, 1, 1, 1, 1, 1], [10, 1, 1, 1, 9, 9, 9]], 0.5)
    rho, a, k = Y.kappa(s, ar, 1)
    need(close(rho, 2/5) and close(a, 2/12) and close(k, (2/5)/(2/12)), (rho, a, k))


@katachi("C7")
def _():
    for i in range(4):
        g = np.zeros((4, 3))
        g[i] = 1.0
        need(np.array_equal(Y.grad2(g), np.ones(3)), i)


# ---------- 門 ----------
def words_of(w=(Y.W_NO, [])):
    return {ph: (w[0], list(w[1])) for ph in Y.PHASES}


ALL_OK = {"L": True, "H": True}


def group_fails(name):
    final = Y.judge({"ほか": True, name: False}, ALL_OK, words_of())
    return all(final[ph][0] == Y.W_UNREAD for ph in Y.PHASES)


@katachi("D1")
def _():
    M = 54
    good = list(range(1, M + 1))
    need(Y.gate_states(good, M) and Y.gate_states(good[::-1], M), "鳴った")
    for bad in (good[:-1], good + [M + 1], good[:10] + good[11:] + [M + 1], good[:10] + good[11:]):
        need(not Y.gate_states(bad, M), "鳴らない")


@katachi("D2")
def _():
    M = 54
    tau = Y.TEND/M
    need(Y.gate_times([(m - 0.5)*tau for m in range(1, M + 1)], M), "鳴った")
    need(not Y.gate_times([m*tau for m in range(1, M + 1)], M), "歩の終わり")
    need(not Y.gate_times([(m - 1)*tau for m in range(1, M + 1)], M), "歩の始め")


def base_head(N=48, r=100.0, shift=0.3, Nc=40):
    M = Y.STEPS[N]
    return dict(N=N, Nc=Nc, M=M, r=r, mmu=1.0, center=[Y.CENTER[0] + shift/N, Y.CENTER[1] + shift/N], shift=shift, NTH=64*Nc,
                CASE="tgs", WT="mass", SGM=0.1, R=Y.RAD, T=Y.TEND, tau=Y.TEND/M, sha256={"ts.py": "x"})


@katachi("D3")
def _():
    need(Y.gate_head(base_head(), 48, 100.0, 0.3) == [], "鳴った")
    for key, val in (("N", 36), ("r", 1000.0), ("mmu", 10.0), ("shift", -0.3), ("center", list(Y.CENTER)), ("NTH", 32*40)):
        h = base_head()
        h[key] = val
        need(key in Y.gate_head(h, 48, 100.0, 0.3), key)
    need(group_fails("組のそろい：頭の設定"), "組の門")


@katachi("D4")
def _():
    s = {"ts.py": "a", "r2space.py": "b"}
    need(Y.gate_version({36: s, 48: dict(s), 60: dict(s)}), "鳴った")
    d = {"ts.py": "c", "r2space.py": "b"}
    need(not Y.gate_version({36: s, 48: d, 60: s}), "48 が違う")
    need(not Y.gate_version({36: s, 48: s, 60: d}), "60 が違う")
    ta = {"ta.py": "t", "r2space.py": "b"}
    need(Y.gate_version({36: s, 48: s, 60: ta}, "t"), "ta.py の版で鳴った")
    need(not Y.gate_version({36: s, 48: s, 60: ta}, "u"), "ほかの版")
    need(not Y.gate_version({36: s, 48: s, 60: {"ta.py": "t", "r2space.py": "z"}}, "t"), "共通の台本が違う")


def a_table():
    return {(n, ph, j): 0.1*j + 0.001*n for n in Y.GRIDS for ph in Y.PHASES for j in Y.JS}


@katachi("D5")
def _():
    ex = a_table()
    for key in ex:
        bad, ok = dict(ex), dict(ex)
        bad[key] = ex[key]*1.011
        ok[key] = ex[key]*1.009
        need(not Y.gate_area_match(bad, ex) and Y.gate_area_match(ok, ex), key)
    need(group_fails("帯の面積"), "組の門")


@katachi("D6")
def _():
    w = np.full(20, 0.05)
    inb = [np.arange(20) < k for k in (3, 6, 9)]
    v = Y.sums7(w, np.ones(20), inb)
    need(Y.gate_area_sum(v), "鳴った")
    r = v.copy()
    r[4] += 1e-15
    need(Y.gate_area_sum(r), "丸めで鳴った")
    d = v.copy()
    d[4] += 0.05                                          # 帯 1 の点を外にも数える
    need(not Y.gate_area_sum(d), "鳴らない")
    need(group_fails("面積"), "組の門")


@katachi("D7")
def _():
    e = {ph: np.ones(7) for ph in Y.PHASES}
    fl = {ph: np.full(7, 0.9e-4) for ph in Y.PHASES}
    need(all(all(v) for v in Y.gate_floor(fl, e).values()), "鳴った")
    fl["H"] = fl["H"].copy()
    fl["H"][6] = 1.1e-4
    g = Y.gate_floor(fl, e)
    need(g["H"] == [True]*5 + [False] and all(g["L"]), g)
    z = {ph: np.zeros(7) for ph in Y.PHASES}
    need(all(all(v) for v in Y.gate_floor(z, z).values()), "空の領域（両方 0）は合")
    need(not all(Y.gate_floor({ph: np.full(7, 1e-30) for ph in Y.PHASES}, z)["L"]), "e が 0 で床が正は否")
    need(group_fails("床"), "組の門")


@katachi("D8")
def _():
    e = {n: 1.0 for n in Y.GRIDS}
    need(Y.gate_dominance({n: 0.1 for n in Y.GRIDS}, e) and Y.gate_dominance({n: 0.099 for n in Y.GRIDS}, e), "鳴った")
    k = {36: 0.05, 48: 0.101, 60: 0.05}
    need(not Y.gate_dominance(k, e), "鳴らない")
    final = Y.judge({"床": True}, {"L": True, "H": Y.gate_dominance(k, e)}, words_of())
    need(final["H"] == (Y.W_UNREAD, [Y.R_DOM]) and final["L"][0] == Y.W_NO, final)


@katachi("D9")
def _():
    need(Y.gate_tool1([1.0]*18, [0.0]*10), "鳴った")
    need(not Y.gate_tool1([1.0]*17 + [1.0 + 1e-9], [0.0]*10), "鳴らない")
    w = np.linspace(1, 2, 60)
    inb = [np.arange(60) < k for k in (10, 20, 30)]
    v = Y.sums7(w, np.ones(60), inb)
    k = [Y.kappa(v, v, j)[2] for j in Y.JS]
    need(Y.gate_tool1(k, [Y.slope(0.5, k[0], 0.4, k[0])]), (k,))
    need(group_fails("道具 1（一様）"), "組の門")


@katachi("D10")
def _():
    need(Y.gate_tool2([0.75]*3, [0.5]*2), "鳴った")
    for i in range(3):
        m = [0.75]*3
        m[i] = 0.74
        need(not Y.gate_tool2(m, [0.5]*2), "主")
    for i in range(2):
        c = [0.5]*2
        c[i] = 0.49
        need(not Y.gate_tool2([0.75]*3, c), "確かめ")
    need(group_fails("道具 2（集まる）"), "組の門")


@katachi("D11")
def _():
    need(Y.gate_control_k([0.25]*3), "鳴った")
    for i in range(3):
        m = [0.25]*3
        m[i] = 0.26
        need(not Y.gate_control_k(m), "鳴らない")
    # 確かめが .9 でも鳴らない（門の中の傾きの組で）
    agg = {}
    for i, n in enumerate(Y.GRIDS):
        a = (0.56, 0.45, 0.37)[i]
        kp = (1.0, (0.56/0.45)**0.9, 1.0)[i]             # 主 0、確かめ 36-48 が .9
        area = np.array([1.0] + [a]*3 + [1 - a]*3)
        k = np.array([1.0] + [a*kp]*3 + [1 - a*kp]*3)
        agg[n] = {f: {ph: (k if f == "k" else area) for ph in Y.PHASES} for f in ("area", "one", "exp", "k")}
    gates, rec = Y.exact_tool_gates(agg)
    need(gates["対照 k"] and rec["k_L"]["conf_j2"][0] > 0.89, (gates, rec["k_L"]))
    need(group_fails("対照 k"), "組の門")


@katachi("D12")
def _():
    for name in ("組のそろい：状態の数", "組のそろい：段の時刻", "組のそろい：頭の設定", "組のそろい：台本の版", "帯の面積", "面積", "床",
                 "道具 1（一様）", "道具 2（集まる）", "対照 k"):
        for dom in ({"L": True, "H": True}, {"L": False, "H": True}, {"L": False, "H": False}):
            final = Y.judge({name: False}, dom, words_of((Y.W_YES, [])))
            need(all(final[ph] == (Y.W_UNREAD, [f"門：{name}"]) for ph in Y.PHASES), final)
    final = Y.judge({"床": True}, {"L": False, "H": True}, words_of((Y.W_YES, [])))
    need(final["L"][0] == Y.W_UNREAD and final["H"][0] == Y.W_YES, "代わりが支配は相ごと")


# ---------- まとめ ----------
def fin(L, H):
    return {"L": (L[0], list(L[1])), "H": (H[0], list(H[1]))}


NO, YES = (Y.W_NO, []), (Y.W_YES, [])
DOM, MIDW, GRIDW = (Y.W_UNREAD, [Y.R_DOM]), (Y.W_UNREAD, [Y.R_MID]), (Y.W_UNREAD, [Y.R_GRID])


def body(f):
    s = Y.group_sentence(f)
    need(s.startswith(Y.PREFIX), s)
    return s[len(Y.PREFIX) + 1:]


@katachi("E1")
def _():
    need(body(fin(NO, NO)) == Y.W_NO, body(fin(NO, NO)))


@katachi("E2")
def _():
    need(body(fin(YES, NO)) == "軽い相で集まっている", body(fin(YES, NO)))
    need(body(fin(NO, YES)) == "重い相で集まっている", body(fin(NO, YES)))
    need(body(fin(YES, YES)) == "軽い相と重い相で集まっている", body(fin(YES, YES)))


@katachi("E3")
def _():
    need(body(fin(YES, DOM)) == "軽い相で集まっている。重い相は読めない（代わりが支配）", body(fin(YES, DOM)))


@katachi("E4")
def _():
    for f in (fin(NO, DOM), fin(NO, MIDW)):
        s = body(f)
        need(s.startswith(Y.W_UNREAD) and "軽い相：集まっていない" in s and "重い相：読めない" in s, s)


@katachi("E5")
def _():
    kinds = (NO, YES, DOM, MIDW)
    for a in kinds:
        for b in kinds:
            need(Y.group_sentence(fin(a, b)).startswith(Y.PREFIX), (a, b))


@katachi("E6")
def _():
    finals = {g: fin(NO, MIDW) for g in Y.GROUPS}
    finals["c0"] = fin(NO, GRIDW)
    out = Y.four_groups(finals)
    need(out[0].startswith("今の格子の、この問題の 4 組で：") and "組で替わる" not in out[0] and "主の組" in out[1], out)


@katachi("E7")
def _():
    for g in Y.GROUPS:
        finals = {k: fin(NO, NO) for k in Y.GROUPS}
        finals[g] = fin(NO, YES)
        out = Y.four_groups(finals)
        need(out[0] == "組で替わる" and len(out) == 5 and any("（主の組）" in s for s in out), out)


@katachi("E8")
def _():
    main, conf = Y.slopes3(pg(A3, (1, 1, 1), grids=(36, 60)))
    need(word({f: main for f in Y.TARGETS}, {f: conf for f in Y.TARGETS})[0] == Y.W_UNREAD, "2 格子で読めた")
    d = pg(A3, (1, 1, 1))
    d[24] = d[36]
    try:
        Y.slopes3(d)
    except ValueError:
        return
    need(False, "格子 24 を受け付けた")


# ---------- 記録 ----------
def series(vals):
    return np.array([[v]*7 for v in vals], float)


@katachi("F1")
def _():
    r = Y.q_record(series([2.0]*8), 36, [None] + [False]*7)
    need(all(close(r[f"j{j}"]["concentration"], 1/8) for j in Y.JS), r["j1"])


@katachi("F2")
def _():
    r = Y.q_record(series([1, 1, 9, 1, 1, 1]), 36, [None] + [False]*5)
    for j in Y.JS:
        d = r[f"j{j}"]
        need(d["step_of_max"] == 3 and d["top5"][0]["step"] == 3 and len(d["top5"]) == 5, d)
        need(close(d["Q"]/(3*36**3.5), 1), d["Q"])


@katachi("F3")
def _():
    a, b = [(1, 1), (1, 2)], [(1, 1), (2, 2)]
    fl = Y.changed_flags([a, a, b, b, b])
    need(fl == [None, False, True, False, False], fl)
    r = Y.q_record(series([1, 1, 5, 1, 1]), 36, fl)
    need(close(r["changed_fraction"], 1/4) and r["j1"]["top5"][0]["cut_changed"] is True, r)


@katachi("F4")
def _():
    s1, s2 = series([1, 1, 1, 1]), series([4, 0, 0, 0])
    q1, q2 = (Y.q_record(s, 36, [None, False, False, False])["j1"]["Q"] for s in (s1, s2))
    need(q1 != q2, "Q が替わらない")
    out = []
    for s in (s1, s2):
        agg = {}
        for i, n in enumerate(Y.GRIDS):                   # 面積は格子ごとに違え、帯の分は面積どおり（kappa = 1）
            area = np.array([1.0] + [A3[i]]*3 + [1 - A3[i]]*3)
            agg[n] = {"e": {"L": Y.time_sum(s, 1.0)*area}, "area": {"L": area}}
        main, conf = Y.slopes3(Y.grid_table(agg, "e", "L"))
        out.append(word({f: main for f in Y.TARGETS}, {f: conf for f in Y.TARGETS}))
    need(out[0] == out[1] == (Y.W_NO, []), out)
    need(not {"q_record", "grid_records"} & set(Y.judge_group.__code__.co_names), "語の関数が Q を呼ぶ")


@katachi("F5")
def _():
    B = [1, 1, 2, 2, 3, 3]
    s = np.array([[10, b, b, b, 10 - b, 10 - b, 10 - b] for b in B], float)
    ar = series([1]*6)
    ar[:, 1:4], ar[:, 4:] = 0.5, 0.5
    p = Y.partial_kappas(s, ar, 0.1)
    for key, want in (("third1", 0.2), ("third2", 0.4), ("third3", 0.6), ("first3", 4/15)):
        need(all(close(v, want) for v in p[key]), (key, p[key]))


# ---------- 作った状態（小さい格子） ----------
_FAKE = {}


def fake():
    """作った状態の置き場（1 度だけ作る）。y = Pi u + 小さい核の揺らし（e が 0 でないように）。"""
    if _FAKE:
        return _FAKE
    mod = Y.load_step()
    d = os.path.join(_TMP, "run")
    os.makedirs(d)
    rng = np.random.default_rng(0)
    for m, t, c in Y.exact_curves(mod, N0, M0, NC0, 0.0, Y.TEND, R0, CT0):
        S, Z = Y.build_space(mod, c, N0)
        q = Y.fit_points(mod, c, N0, RHO0)
        (p,), _bad = Y.project(mod, S, Z, q, [Y.exact_target(mod, q, t)])
        dz = Z @ rng.standard_normal(Z.shape[1])
        y = p + 1e-2*np.linalg.norm(p)/np.linalg.norm(dz)*dz
        np.savez(os.path.join(d, f"st_{m:03d}.npz"), cm=c, ym=y, t=t)
        if m == 1:
            _FAKE.update(c=c, t=t, S=S, y=y, p=p)
    with open(os.path.join(d, "log"), "x") as fh:
        fh.write(json.dumps(dict(head=base_head(48, RHO0, 0.0, NC0))) + "\n")
    _FAKE.update(dir=d, mod=mod)
    return _FAKE


def snapshot(d):
    out = {}
    for f in sorted(os.listdir(d)):
        p = os.path.join(d, f)
        with open(p, "rb") as fh:
            out[f] = (hashlib.sha256(fh.read()).hexdigest(), os.stat(p).st_mtime_ns)
    return out


@katachi("C5")
def _():
    f = fake()
    mod = f["mod"]
    pts, cut = mod.R.cell_points(mod.R.Curve(f["c"], N0), 8, ngc=16)
    masks = Y.band_masks(cut, N0)
    for ph in Y.PHASES:
        x, y, w = pts[ph]
        v = Y.sums7(w, np.ones_like(w), Y.in_bands(masks, x, y, N0))
        need(Y.gate_area_sum(v) and v[1] > 0 and v[1] <= v[2] <= v[3], (ph, v))


@katachi("C8")
def _():
    f = fake()
    mod, S = f["mod"], f["S"]
    for ph in Y.PHASES:
        x, y, w = S.pts[ph]
        gy, gp = Y.grads_at(S, ph, x, y, [f["y"], f["p"]])
        gx = Y.exact_grad(mod, x, y, f["t"])
        fl = Y.error_fields(gy, gp, gx)
        scale = max(Y.grad2(gy).max(), Y.grad2(gx).max())
        need(np.abs(Y.grad2((gy - gp) + (gp - gx)) - fl["ep"]).max() <= 1e-12*scale, "e + k")
        need(np.abs(Y.grad2((gy - gp) - (gp - gx)) - fl["em"]).max() <= 1e-12*scale, "e - k")
        # 厳密な勾配の符号：u の差分と照らす
        d = 1e-6
        xs, ys = x[:50], y[:50]
        fd = [(np.array(mod.D.u_tg(xs + d, ys, f["t"])) - np.array(mod.D.u_tg(xs - d, ys, f["t"])))/(2*d),
              (np.array(mod.D.u_tg(xs, ys + d, f["t"])) - np.array(mod.D.u_tg(xs, ys - d, f["t"])))/(2*d)]
        need(np.abs(np.stack([fd[0][0], fd[1][0], fd[0][1], fd[1][1]]) - gx[:, :50]).max() <= 1e-6, "厳密な勾配")


@katachi("G1")
def _():
    nowhere = os.path.join(_TMP, "nowhere")               # 開こうとすれば FileNotFoundError になる
    for fn in (lambda: Y.read_head(nowhere, False), lambda: Y.state_numbers(nowhere, False), lambda: Y.read_time(nowhere, 1, False),
               lambda: Y.read_state(nowhere, 1, False), lambda: Y.one_state(nowhere, N0, 1, M0, NC0, RHO0, False)):
        need(stops(fn, "旗"), "開こうとした")
    com = ["--group", "r1000", "--expect-sha", Y.script_sha(), "--mem-gb", "0", "--out", os.path.join(_TMP, "g1.json")]
    need(stops(lambda: Y.main(["ichi", *com, "--dir60", nowhere]), "旗"), "ichi")
    need(stops(lambda: Y.main(["kumi", *com, "--dir36", nowhere, "--dir48", nowhere, "--dir60", nowhere, "--genmitsu", nowhere]), "旗"), "kumi")


@katachi("G2")
def _():
    f = fake()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
        res = Y.one_state(f["dir"], N0, 1, M0, NC0, RHO0, True)
    need(set(res) == {"N", "state", "time_ok", "seconds", "peak_GB", "floor_pass", "floor_all", "area_sum_ok",
                      "points_without_node_weight"}, sorted(res))
    need(res["floor_all"] and res["time_ok"] and res["area_sum_ok"], res)
    need(all(isinstance(v, bool) for ph in res["floor_pass"].values() for v in ph), "真偽だけ")
    need(set(res["seconds"]) == {"total", "space", "fit", "grad_and_sum"}, res["seconds"])
    text = buf.getvalue() + json.dumps(res, default=Y._json_default)
    for key in ('"B"', '"A"', "rho", "kappa", '"Q', "Q_h", '"e"', '"k"'):
        need(key not in text, key)


@katachi("G3")
def _():
    f = fake()
    before = snapshot(f["dir"])
    Y.state_numbers(f["dir"], True)
    Y.read_head(f["dir"], True)
    with contextlib.redirect_stdout(io.StringIO()):
        Y.run_grid(f["dir"], N0, M0, NC0, RHO0, True, Y.Deadline(0))
    need(snapshot(f["dir"]) == before, "置き場が替わった")
    need(stops(lambda: Y.check_out(os.path.join(f["dir"], "x.json"), [f["dir"]])), "置き場の中に書ける")
    old = os.path.join(_TMP, "old.json")
    Y.write_new(old, {})
    need(stops(lambda: Y.check_out(old, [f["dir"]])), "在るファイルに書ける")


@katachi("G4")
def _():
    sha = Y.script_sha()
    with open(Y.__file__, "rb") as fh:
        need(sha == hashlib.sha256(fh.read()).hexdigest(), "SHA")
    need(Y.check_sha(sha, True) == sha, "合う値で止まった")
    need(stops(lambda: Y.check_sha("0"*64, True)) and stops(lambda: Y.check_sha("0"*64, False)) and stops(lambda: Y.check_sha(None, True)),
         "違う値で止まらない")
    out = os.path.join(_TMP, "g4.json")
    saved = Y.read_head, Y.gate_head, Y.one_state, Y.load_step, Y.module_shas
    try:                                                  # 出力の頭だけを見る（計算と置き場は偽物）
        Y.read_head = lambda d, allow: dict(Nc=NC0)
        Y.gate_head = lambda *a: []
        Y.one_state = lambda *a: dict(dummy=True)
        Y.load_step = lambda *a: None
        Y.module_shas = lambda mod: {}
        with contextlib.redirect_stdout(io.StringIO()):
            Y.main(["ichi", "--group", "r1000", "--expect-sha", sha, "--mem-gb", "0", "--out", out,
                    "--dir60", os.path.join(_TMP, "nowhere"), "--hiraku"])
    finally:
        Y.read_head, Y.gate_head, Y.one_state, Y.load_step, Y.module_shas = saved
    with open(out) as fh:
        need(json.load(fh)["head"]["script_sha256"] == sha, "頭に SHA が無い")


_EX = {}


def exact():
    if not _EX:
        mod = Y.load_step()
        with contextlib.redirect_stdout(io.StringIO()):
            _EX.update(Y.exact_grid(mod, N0, M0, NC0, 0.0, RHO0, Y.Deadline(0), Y.TEND, R0, CT0))
    return _EX


@katachi("X1")
def _():
    f = fake()
    with contextlib.redirect_stdout(io.StringIO()):
        g = Y.run_grid(f["dir"], N0, M0, NC0, RHO0, True, Y.Deadline(0))
    ex = exact()
    res = Y.judge_group({n: g for n in Y.GRIDS}, {n: ex["agg"] for n in Y.GRIDS}, {"対照 k": True}, {"組のそろい：状態の数": True})
    need(res["gates"]["帯の面積"] and res["gates"]["面積"] and res["gates"]["床"], res["gates"])
    need(all(res["final"][ph][0] == Y.W_UNREAD for ph in Y.PHASES), "同じ格子 3 つで語が出た")
    agg = {n: Y.aggregate(g) for n in Y.GRIDS}
    json.dumps(dict(res=res, rec=Y.value_records(agg, ("e", "ep", "em", "k")), step=Y.grid_records(g),
                    series=dict(series=g["series"], cuts=g["cuts"])), default=Y._json_default)


@katachi("X2")
def _():
    ex = exact()
    gates, rec = Y.exact_tool_gates({n: ex["agg"] for n in Y.GRIDS})
    need(set(gates) == {"道具 1（一様）", "道具 2（集まる）", "対照 k"}, gates)
    for ph in Y.PHASES:
        for j in Y.JS:
            need(close(Y.kappa(ex["agg"]["one"][ph], ex["agg"]["area"][ph], j)[2], 1, 1e-10), "一様で kappa が 1 でない")
    need(ex["area_sum_ok"], "面積")
    json.dumps(dict(g=ex, rec=rec), default=Y._json_default)


def main():
    global _TMP
    t0 = time.time()
    missing = [n for n in ORDER if n not in RESULT]
    bad = list(missing)
    with tempfile.TemporaryDirectory(prefix="tameshi_", dir=HERE) as tmp:
        _TMP = tmp
        for name in ORDER:
            if name in missing:
                print(f"{name} 外れ（試しが無い）")
                continue
            try:
                RESULT[name]()
                print(f"{name} 外れ 0", flush=True)
            except BaseException as e:                    # SystemExit も外れにする
                if isinstance(e, KeyboardInterrupt):
                    raise
                bad.append(name)
                print(f"{name} 外れ", flush=True)
                traceback.print_exc()
    print(f"計 {len(ORDER)} 形、外れ {len(bad)}{('：' + ' '.join(bad)) if bad else ''}、{time.time() - t0:.0f} s")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
