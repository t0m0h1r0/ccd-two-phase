"""892_kazoe.md の台本（診断。合否に使わない）。続く 2 つの段の結びの行と界面の積率の行を積んだ G の最小の特異値 beta_n を、
済んだ走りの状態のファイル（st_NNN.npz の cm）から数える。走りの置き場は引数で受け、読むだけ。

  python 892_kazoe.py strip                     道具の行 1〜3・(N) の範囲のまっすぐな界面（crest は要るが、走りは読まない）
  python 892_kazoe.py circle                    道具の行 3〜5（始めの円、N = 24）
  python 892_kazoe.py match  走りの置き場 k     道具の行 6（走りの部品 RM.space と、記録の smin・ym の長さ）
  python 892_kazoe.py run    走りの置き場 出力.jsonl n0 n1   組 (n-1, n)、n = n0..n1-1 を数える
  python 892_kazoe.py itiretu                   落ちる訳の一番簡単な例（値の後に足した）
  python 892_kazoe.py kaku   走りの置き場 出力.jsonl n0 n1   値の後に足した分け（T の角）
  python 892_kazoe.py worst  走りの置き場 n     場所と窓
  python 892_kazoe.py sum    出力.jsonl ...     表
環境は crest/step/env.sh theoremA N 1（strip・circle は 24）。
"""
import importlib.util
import json
import pathlib
import sys
import time
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "crest" / "step"))
import scipy.sparse as sps                     # noqa: E402
import fastA                                   # noqa: E402,F401  走りと同じ差し替え（値は替わらない）
import r3t as RUN                              # noqa: E402
import r2space as R                            # noqa: E402
from curve import evalz                        # noqa: E402
import t4                                      # noqa: E402

PRIME = 2147483647
WL = 1 / 101


def phi(y, d=0):
    y = np.asarray(y, float)
    return t4.phi(y.ravel(), d).reshape(y.shape)


def kk(y):
    """k(y) = sum_{k>=0} phi~'(y - 1/2 - k)（台は |y| < 3）。"""
    return sum(phi(y - .5 - k, 1) for k in range(6)) * (np.abs(y) < 3)


# ---------- 行の作り（まっすぐな例・円・走りに共通） ----------
class Conf:
    """1 つの配置。nodes[ph] = 甲の節点の集まり、ties[ph] = {外の節点: [(内の節点, 整数)]}（乙の節点も入る）、
    曲線の点 X（格子の幅の単位）、Np = |X'| n（同）、sig・w、Nc、key(ph, i, k) = 節点の名。"""

    def __init__(s, nodes, ties, X, Np, sig, w, Nc, key=None, rbar=None):
        s.nodes, s.ties, s.X, s.Np, s.sig, s.w, s.Nc = nodes, ties, X, Np, sig, w, Nc
        s.key = key or (lambda i, k: (i, k))
        s.rbar = rbar or float(np.hypot(*Np.T) @ w / w.sum())

    def rows_T(s, pad):
        """[(相, 外の節点, {(相, 節点): 整数})]"""
        out = []
        for ph in "LH":
            for j, t in s.ties[ph].items():
                if pad or j in s.nodes[ph]:
                    out.append((ph, j, {(ph, i): int(round(c)) for i, c in t if c}))
        return out

    def loc(s):
        """曲線の点の 36 節点の値と、|X'| つきの法線の微分。"""
        if not hasattr(s, "_loc"):
            c = np.floor(s.X).astype(int)
            f = [[phi(s.X[:, d:d + 1] - c[:, d:d + 1] - np.arange(-2, 4), e) for e in (0, 1)] for d in (0, 1)]
            P = (f[0][0][:, :, None] * f[1][0][:, None, :]).reshape(len(c), 36)
            D = (s.Np[:, 0, None, None] * f[0][1][:, :, None] * f[1][0][:, None, :]
                 + s.Np[:, 1, None, None] * f[0][0][:, :, None] * f[1][1][:, None, :]).reshape(len(c), 36)
            u, inv = np.unique(c, axis=0, return_inverse=True)
            s._loc = u, inv.ravel(), P, D
        return s._loc

    def rows_B(s, col, n, wL):
        """値の跳び、重みつきの平均、微分の跳び（3 Nc 行）。col = 列の番号の表。"""
        u, inv, P, D = s.loc()
        per = lambda y: (y + s.Nc / 2) % s.Nc - s.Nc / 2
        m = np.arange(s.Nc)[:, None]
        Ki, Kh, F = kk(per(s.sig - m)) * s.w, kk(per(s.sig - m - .5)) * s.w, phi(per(s.sig - m)) * s.w / s.rbar
        out = []
        ip = np.arange(0, 36 * len(s.sig) + 1, 36)
        for ph in "LH":
            C = np.array([[col.get((ph, s.key(i + a, k + b)), -1) for a in range(-2, 4) for b in range(-2, 4)] for i, k in u])[inv]
            miss = C < 0
            assert np.abs(P[miss]).sum() + np.abs(D[miss]).sum() < 1e-12     # 節点が無いのは台の端だけ
            C = np.where(miss, 0, C)
            out.append([sps.csr_matrix((np.where(miss, 0, V).ravel(), C.ravel(), ip), shape=(len(s.sig), n)) for V in (P, D)])
        (PL, DL), (PH, DH) = out
        mul = lambda K, A: np.asarray((A.T @ K.T).T)
        return np.vstack([mul(Ki, PL) - mul(Ki, PH), wL * mul(Kh, PL) + (1 - wL) * mul(Kh, PH), mul(F, DL) - mul(F, DH)])


def extra(first, second):
    """first の後に second を積む時に足される独立な行（second の番号）。first の行は、外の節点ごとに自分だけの列 -1 を持つ。
    first で外の節点を消した残りを、素数を法として消去（法の下で独立なら本当に独立）。"""
    sub = {(ph, j): t for ph, j, t in first}
    piv, keep = {}, []
    for i, (ph, j, t) in enumerate(second):
        if sub.get((ph, j)) == t:
            continue
        r = {}
        for q, c in [((ph, j), -1)] + list(t.items()):
            for q1, c1 in (sub[q].items() if q in sub else ((q, 1),)):
                r[q1] = r.get(q1, 0) + c * c1
        r = {q: c % PRIME for q, c in r.items() if c % PRIME}
        for q in list(piv):                    # piv の行は互いに消していないので、順に
            if r.get(q):
                f = r[q]
                for a, v in piv[q].items():
                    r[a] = (r.get(a, 0) - f * v) % PRIME
        r = {q: c for q, c in r.items() if c}
        if r:
            q = min(r)
            inv = pow(r[q], PRIME - 2, PRIME)
            piv[q] = {a: v * inv % PRIME for a, v in r.items()}
            keep.append(i)
    return keep


def smin(A):
    return float(np.linalg.svd(A, compute_uv=False)[-1])


def fill(T, col, n):
    M = np.zeros((len(T), n))
    for i, (ph, j, t) in enumerate(T):
        M[i, col[ph, j]] = -1
        for q, c in t.items():
            M[i, col[q]] += c
    return M / np.linalg.norm(M, axis=1)[:, None]


def pair(ca, cb, pad=False, wL=WL, full=False, one=True, bt=True):
    """続く 2 つの配置の数。k = 0, 1 で、自分の表を先に積む。"""
    t0 = time.perf_counter()
    TT = [c.rows_T(pad) for c in (ca, cb)]
    col = {}
    for c, T in zip((ca, cb), TT):
        for ph, j, t in T:
            col.setdefault((ph, j), len(col))
            for q in t:
                col.setdefault(q, len(col))
        for ph in "LH":
            for q in c.nodes[ph]:
                col.setdefault((ph, q), len(col))
    n = len(col)
    com = [q for q in col if all(q[1] in c.nodes[q[0]] for c in (ca, cb))]
    com = set(com)
    o = dict(b=[], b1=[], bT=[], rows=[], cols=n)
    keepG = []
    ts = time.perf_counter()
    for k, c in enumerate((ca, cb)):
        ke = extra(TT[k], TT[1 - k])
        D = [TT[1 - k][i] for i in ke]
        o.setdefault("nD", []).append(sum((ph, j) in com for ph, j, _ in D))
        T = fill(TT[k] + D, col, n)
        B = c.rows_B(col, n, wL)
        G = np.vstack([T, B])
        o["b"].append(smin(G[:, np.abs(G).max(0) > 0]))
        o["rows"].append(len(G))
        keepG.append((T, B, len(TT[k]), D, TT[k]))
    assert o["rows"][0] == o["rows"][1]        # 積む順を替えても、2 つの表の階数は同じ
    o["t_run"] = time.perf_counter() - ts + (ts - t0)
    for T, B, m, D, _ in keepG:
        if one:
            G = np.vstack([T[:m], B])
            o["b1"].append(smin(G[:, np.abs(G).max(0) > 0]))
        if bt:
            for key, A in (("bT", T), ("bT1", T[:m])):
                Q = np.linalg.qr(A.T)[0]
                o.setdefault(key, []).append(smin(B - (B @ Q) @ Q.T))
    o["beta"] = min(o["b"])
    if one:
        o["ratio"] = min(x / y for x, y in zip(o["b"], o["b1"]))
    if bt:
        o["betaT"] = min(o["bT"])
        o["ratioT"] = min(x / y for x, y in zip(o["bT"], o["bT1"]))
    return (o, keepG, col) if full else o


# ---------- 走りの状態から ----------
class St(R.Space):
    """Space の、点・節点・曲線の点だけ（質量と粘性の行列は作らない）。節点の決めは r2space.Space.__init__ と同じ字。"""
    PAD = 1

    def __init__(s, c, N, ngc=16, nq=28):
        s.N, s.c, s.cv = N, c, R.Curve(c, N)
        s.pts, s.cut = R.cell_points(s.cv, 8, 6, 55, ngc)
        s.nodes, s.off, s.raw, n0 = {}, {}, {}, 0
        for ph in "LH":
            x, y, _ = s.pts[ph]
            base = np.unique(np.stack([np.floor(x * N).astype(int), np.floor(y * N).astype(int)], 1), axis=0)
            pad = np.unique(np.concatenate([(base + np.array([p, q])) % N for p in (-1, 0, 1) for q in (-1, 0, 1)]), axis=0)
            act = lambda cells: sorted({((i + a) % N, (k + b) % N) for i, k in cells for a in range(-2, 4) for b in range(-2, 4)})
            s.raw[ph] = set(act(base))
            nd = act(pad)
            s.nodes[ph] = {q: j for j, q in enumerate(nd)}
            s.off[ph] = n0
            n0 += len(nd) + (2 if ph == "H" else 0)
        s.ndof, s.nq_curve = n0, nq
        s._curve_quad()

    def evalv(s, *a, **k):
        return None


def conf(c, N, nq=28):
    """曲線の係数から Conf。t = 作り直しの時間。"""
    t0 = time.perf_counter()
    S = St(c, N, RUN.RM.NGC, nq)
    R.build_ext(S, 1)
    ties = {ph: S.ext_rows[ph][1] for ph in "LH"}
    C = Conf(S.raw, ties, S.Xc * N, S.Nv * N, S.sig, S.wsig, len(c), key=lambda i, k: (i % N, k % N))
    C.S, C.c, C.t = S, c, time.perf_counter() - t0
    s = np.arange(0, len(c), 1 / 64)
    r = np.abs(evalz(c, s, 1)) * N
    C.r = [float(r.min()), float(r.max())]
    return C


def load(d, k):
    return np.load(f"{d}/st_{k:03d}.npz", allow_pickle=False)["cm"]


def head(d):
    h = json.loads(open(f"{d}/log").readline())["head"]
    assert h["r"] == 100. and h["shift"] == 0. and h["WT"] == "mass" and h["CASE"] == "tgs" and abs(h["WL"] - WL) < 1e-15, "この走りは読まない"
    return h


def run(d, out, n0, n1):
    h = head(d)
    N = h["N"]
    prev = conf(load(d, n0 - 1), N)
    with open(out, "a") as f:
        for n in range(n0, min(n1, h["M"] + 1)):
            cur = conf(load(d, n), N)
            a, b = pair(prev, cur), pair(prev, cur, pad=True)
            rec = dict(N=N, n=n, r=cur.r, t_conf=cur.t, ko=a, otsu=b)
            print(json.dumps(rec), file=f, flush=True)
            prev = cur


def place(T, B, D, C, u, N):
    """左の特異ベクトル u の一番大きい行の位置と、替わった節点からの距離（h）。"""
    pos = [np.array(j, float) for _, j, _ in T]
    for o in (0, .5, 0):
        z = evalz(C.c, np.arange(C.Nc) + o) * N
        pos += [np.array([a.real, a.imag]) for a in z]
    names = [f"結び {ph}({int(j[0])}, {int(j[1])})" for ph, j, _ in T] + [f"{nm} m={m}" for nm in ("値", "平均", "微分") for m in range(C.Nc)]
    i = int(np.abs(u).argmax())
    z0 = evalz(C.c, np.arange(0, C.Nc, 1 / 16)).mean() * N
    p = pos[i]
    dist = min((float(np.hypot(*(p - np.array(j)))) for _, j, _ in D), default=None)
    return dict(row=names[i], weight=float(u[i] ** 2), deg=float(np.degrees(np.arctan2(p[1] - z0.imag, p[0] - z0.real))),
                dist_changed=dist, share_T=float((u[:len(T)] ** 2).sum()))


def worst(d, n):
    h = head(d)
    N = h["N"]
    ca, cb = conf(load(d, n - 1), N), conf(load(d, n), N)
    o, kp, col = pair(ca, cb, full=True)
    k = int(np.argmin(o["b"]))
    C = (ca, cb)[k]
    T, B, m, D, Tk = kp[k]
    G = np.vstack([T, B])
    u = np.linalg.svd(G, full_matrices=False)[0][:, -1]
    out = dict(N=N, n=n, k=k, beta=o["beta"], ratio=o["ratio"], nD=o["nD"], place=place(Tk + D, B, D, C, u, N),
               changed=[[ph, *map(int, j)] for ph, j, _ in D])
    if D:                                      # 窓（892_hokano_michi.md 2.3 節）
        A, Dm = np.vstack([T[:m], B]), T[m:]
        Q = np.linalg.qr(A.T)[0]
        P1 = (Dm @ Q) @ Q.T
        s, a, dd = smin(Dm - P1), smin(A), float(np.linalg.norm(Dm, 2))
        out.update(s=s, a=a, d=dd, low=s * a / float(np.hypot(s + dd, a)))
        inv = {v: q[1] for q, v in col.items()}
        xy = np.array([inv[i] for i in range(len(inv))], float)
        dj = np.array([min(np.hypot(*(x - np.array(j))) for _, j, _ in D) for x in xy])
        far = np.array([dj[np.abs(r) > 1e-9].max() for r in A])
        for R0 in (7, 9, 13):
            q = np.linalg.qr(A[far <= R0].T)[0] if (far <= R0).any() else np.zeros((A.shape[1], 1))
            PR = (Dm @ q) @ q.T
            out[f"R{R0}"] = [int((far <= R0).sum()), smin(Dm - PR), float(np.linalg.norm(P1 - PR, 2))]
    print(json.dumps(out, ensure_ascii=False))


def kaku(d, out, n0, n1):
    """値の後に足した分け：beta が落ちる歩の訳。sT = T の最小の特異値、sin = 2 つの表の行の空間の 0 でない一番小さい角の正弦（行の選び方・
    尺度に依らない）、bQ = T を正規直交の基に替えた G の最小の特異値。甲だけ。"""
    h = head(d)
    N = h["N"]
    prev = conf(load(d, n0 - 1), N)
    with open(out, "a") as f:
        for n in range(n0, min(n1, h["M"] + 1)):
            cur = conf(load(d, n), N)
            o, kp, col = pair(prev, cur, full=True, one=False, bt=False)
            e = dict(N=N, n=n, b=o["b"], sT=[smin(k[0]) for k in kp], sT1=[smin(k[0][:k[2]]) for k in kp])
            Q = [np.linalg.qr(k[0][:k[2]].T)[0] for k in kp]
            cut = Q[0].shape[1] + Q[1].shape[1] - len(kp[0][0])          # 共通の部分の次元（整数の計算の階数から）
            c = np.linalg.svd(Q[0].T @ Q[1], compute_uv=False)
            e["one"] = float(1 - c[cut - 1])
            e["sin"] = float(np.sqrt(max(0., 1 - c[cut] ** 2))) if cut < len(c) else 1.
            e["bQ"] = [smin(np.vstack([np.linalg.qr(k[0].T)[0].T, k[1]])) for k in kp]
            print(json.dumps(e), file=f, flush=True)
            prev = cur


def itiretu():
    """落ちる訳の一番簡単な例：1 本の線の上で、同じブロック（節点 0〜5）から距離 1・2・3 の外の節点の結びの行（長さ 1）。"""
    from itertools import combinations
    rows = {}
    for t in range(1, 6):
        v = np.zeros(11)
        v[:6] = R.lagrange_int(5 + t)
        v[5 + t] = -1
        rows[t] = v / np.linalg.norm(v)
    for k in (2, 3):
        for q in combinations((1, 2, 3), k):
            print("一列・同じブロック・距離", q, "最小の特異値 %.4f" % smin(np.array([rows[t] for t in q])))


# ---------- 道具の行 ----------
def load_mod(name):
    spec = importlib.util.spec_from_file_location("m" + name, HERE / name)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def strip_conf(s, lab):
    """842_hanjime.Strip の線を Conf に。曲線の点は 892_hokano_michi.rows と同じ（Gauss 6 点 × 12）。"""
    g, wq = np.polynomial.legendre.leggauss(6)
    ns = 12 * s.Nc
    sig, w = ((np.arange(ns)[:, None] + (g + 1) / 2) / 12).ravel(), np.tile(wq / 2 / 12, ns)
    X = np.outer(sig * s.r + s.s0, s.t)
    nodes = {p: set(s.nodes[q]) for p, q in (("L", -1), ("H", 1))}
    ties = {p: s.table(q, lab) for p, q in (("L", -1), ("H", 1))}
    return Conf(nodes, ties, X, np.tile(s.n * s.r, (len(sig), 1)), sig, w, s.Nc, key=lambda i, k: s.red((i, k)))


def strip():
    M = load_mod("892_hokano_michi.py")
    H = M.H
    rng = np.random.default_rng(0)
    dmax = 0.
    for d, P, Nc in (((1, 0), 14, 6), ((1, 1), 10, 6), ((2, 1), 6, 5), ((3, 2), 4, 6)):
        s = H.Strip(d, P, Nc, .3)
        s.build()
        for w in (.5, .01):
            for _ in range(3):
                a, b = (list(rng.choice([-1, 1], P)) for _ in range(2))
                e = pair(strip_conf(s, a), strip_conf(s, b), wL=w)
                dmax = max(dmax, abs(e["b"][0] - M.count(s, [a, b], w)["sG"]), abs(e["b1"][0] - M.count(s, [a], w)["sG"]),
                           abs(e["bT"][0] - M.count(s, [a, b], w)["beta"]))
            e = pair(strip_conf(s, a), strip_conf(s, a), wL=w)
            dmax = max(dmax, abs(e["b"][0] - e["b1"][0]))
    print("道具 2・3：892_hokano_michi との差、同じ表 2 度との差の最大", f"{dmax:.1e}")
    lo = {}
    for d, P in (((1, 0), 28), ((1, 1), 20), ((2, 1), 12), ((3, 1), 9), ((3, 2), 8), ((4, 1), 7)):
        L = P * np.hypot(*d)
        for Nc in range(int(np.ceil(L / 3.066)), int(L / 2.346) + 1):
            s = H.Strip(d, P, Nc, .3)
            s.build()
            for l in ([1] * P, [-1] * P):
                e = pair(strip_conf(s, l), strip_conf(s, l), wL=WL)
                lo[d, round(L / Nc, 3), l[0]] = (e["b"][0], e["bT"][0])
    print("まっすぐ・表 1 つ・w_L = 1/101・間隔", min(k[1] for k in lo), "〜", max(k[1] for k in lo), "組", len(lo),
          "beta1 の最小", min((v[0], k) for k, v in lo.items()), "最大", max(v[0] for v in lo.values()), "betaT の最小", min((v[1], k) for k, v in lo.items()))


def circle():
    from t4 import make_c
    N = 24
    off = ((.5473 - .5) * N, (.5119 - .5) * N)
    mk = lambda Nc: (make_c(Nc, off, N) - (.5473 + .5119j)) * (.26 / .25) + (.5473 + .5119j)
    for Nc in (16, 32, 48):
        c = conf(mk(Nc), N)
        e = pair(c, c)
        print("道具 3・4：円 Nc", Nc, "r", np.round(c.r, 3), "同じ表 2 度", e["beta"], "表 1 つ", min(e["b1"]), "betaT", e["betaT"], "nD", e["nD"], flush=True)
    c = mk(16)
    c2 = c + (.9 + .3j) * 2 / N / N
    v = []
    for nq in (14, 28, 42):
        e = pair(conf(c, N, nq), conf(c2, N, nq))
        v.append((e["beta"], e["ratio"]))
        print("道具 5：Gauss", nq, "beta", e["beta"], "比", e["ratio"], "nD", e["nD"], flush=True)


def match(d, k):
    h = head(d)
    N = h["N"]
    z = np.load(f"{d}/st_{k:03d}.npz", allow_pickle=False)
    P = RUN.RM.space(z["cm"])
    S = P["S"]
    C = conf(z["cm"], N)
    rec = next(r["rec"] for r in map(json.loads, open(f"{d}/log")) if r.get("rec", {}).get("k") == k)
    same = all(S.ext_rows[p][1] == C.ties[p] and list(S.nodes[p]) == list(C.S.nodes[p]) for p in "LH")
    print(f"N={N} 段 {k}：結びの表と節点が RM.space と同じ {same}、自由度 {C.S.ndof} 記録の ym {len(z['ym'])}、"
          f"smin {P['k']['smin_rel']:.15g} 記録 {min(rec['smin_all'], key=lambda v: abs(v - P['k']['smin_rel'])):.15g}")


def summ(files):
    for f in files:
        L = [json.loads(s) for s in open(f)]
        h = [r["n"] for r in L]
        assert len(set(h)) == len(h)
        for nm in ("ko", "otsu"):
            for b, q in (("beta", "ratio"), ("betaT", "ratioT")):
                C = [r for r in L if max(r["ko"]["nD"]) > 0]
                v = np.array([r[nm][b] for r in C])
                u = np.array([r[nm][q] for r in C])
                al = np.array([r[nm][b] for r in L])
                one = "b1" if b == "beta" else "bT1"
                o1 = np.array([min(r[nm][one]) for r in L])
                print(L[0]["N"], nm, b, f"組 {len(L)} 替わった {len(C)} | 最小 {v.min():.3g} (n={C[int(v.argmin())]['n']}) 中央 {np.median(v):.3g} 最大 {v.max():.3g}"
                      f" | 比の最小 {u.min():.3g} (n={C[int(u.argmin())]['n']}) 中央 {np.median(u):.3g}"
                      f" | 全部の組の最小 {al.min():.3g} | 表 1 つの最小 {o1.min():.3g} 中央 {np.median(o1):.3g}")
        nD = [max(r["ko"]["nD"]) for r in L]
        t = np.array([r["ko"]["t_run"] for r in L])
        tc = np.array([r["t_conf"] for r in L])
        print("   nD 中央", np.median(nD), "最大", max(nD), "行", max(r["ko"]["rows"][0] for r in L), "列", max(r["ko"]["cols"] for r in L),
              "| r", min(r["r"][0] for r in L), max(r["r"][1] for r in L), f"| 秒：足す分 中央 {np.median(t):.3f} 最大 {t.max():.3f}、作り直し 中央 {np.median(tc):.3f}")


if __name__ == "__main__":
    m, a = sys.argv[1], sys.argv[2:]
    if m == "strip":
        strip()
    elif m == "itiretu":
        itiretu()
    elif m == "circle":
        circle()
    elif m == "match":
        match(a[0], int(a[1]))
    elif m == "run":
        run(a[0], a[1], int(a[2]), int(a[3]))
    elif m == "kaku":
        kaku(a[0], a[1], int(a[2]), int(a[3]))
    elif m == "worst":
        worst(a[0], int(a[1]))
    elif m == "sum":
        summ(a)
