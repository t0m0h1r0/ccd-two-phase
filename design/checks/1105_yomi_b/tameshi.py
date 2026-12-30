"""#1105 固定の表の 8 節の、作った状態の試し（台本 B）。本物の状態は開かない。
使い方：python3 -I tameshi.py --kazu kotei980.json [--mem-gb 4] [--only 1,2,...]
  --kazu：980 の始めの形の数（M.katachi・M.R・M.setten・kyotsu）を読むだけ。
出力：1 行 1 件「試 番号 OK|NG 名 数」。終わりに「NG の数 n」と、格子 48 の 1 状態の秒。符号は NG が在れば 1。"""
import os, sys, math, json, time, argparse, tempfile, importlib.util
import numpy as np

_spec = importlib.util.spec_from_file_location("yomi", os.path.join(os.path.dirname(os.path.abspath(__file__)), "yomi.py"))
Y = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(Y)
P = np.polynomial.polynomial

SEED = 1105
RHO = dict(L=0.5, H=1.0)
GAM = 0.001
NG_ROWS = []


def row(no, ok, name, info=""):
    ok = bool(ok)
    if not ok:
        NG_ROWS.append((no, name))
    print("試 %s %s %s %s" % (no, "OK" if ok else "NG", name, info), flush=True)


# ---------------- 形 ----------------
def interp(z):
    """節点 k で z_k を通る係数（巡回の連立。φ̃ の節点の値 24/45・10/45・1/90）"""
    n = len(z)
    k = np.arange(n)
    lam = (24 + 20*np.cos(2*np.pi*k/n) + np.cos(4*np.pi*k/n))/45
    return np.fft.ifft(np.fft.fft(z)/lam)


def ellipse(N, rx, ry, ctr):
    n = 2*N//3
    t = 2*np.pi*np.arange(n)/n
    return interp(ctr + rx*np.cos(t) + 1j*ry*np.sin(t))


def circle(N, R=0.25):
    return ellipse(N, R, R, 0.5 + 0.31/N + 1j*(0.5 + 0.17/N))


def square(N=48, w=0.23, side=8):
    """係数を辺の上に等間隔に並べた、角の丸い閉曲線（反時計回り）。戻り：係数と、直線の区間 j"""
    assert 4*side == 2*N//3
    ctr = 0.5 + 0.3/N + 1j*(0.5 + 0.17/N)
    corners = [-w - 1j*w, w - 1j*w, w + 1j*w, -w + 1j*w]
    c = np.array([ctr + corners[q] + (corners[(q + 1) % 4] - corners[q])*m/side for q in range(4) for m in range(side)])
    Nc = len(c)

    def on_line(j):
        z = c[(j + np.arange(-2, 4)) % Nc]
        return np.ptp(z.real) < 1e-12 or np.ptp(z.imag) < 1e-12
    return c, {j for j in range(Nc) if on_line(j)}


def shape980(N, kz, pos="1"):
    """980 の始めの形（mondai980 の M の作り）"""
    n = 2*N//3
    ctr = 0.5 + np.array(kz["kyotsu"]["ichi"][pos]["v"] if isinstance(kz["kyotsu"]["ichi"].get(pos), dict) else kz["kyotsu"]["ichi"]["v"][pos])/N
    ka = kz["M"]["katachi"]["v"]
    R = kz["M"]["R"]["v"]
    Z0 = complex(*ctr)
    q = 1/np.sqrt(1 + sum(a*a for _, a, _ in ka)/2)

    def zf(t):
        return Z0 + R*q*(1 + sum(a*np.cos(m*(t - p)) for m, a, p in ka))*np.exp(1j*t)
    if kz["M"]["setten"]["v"] == "kakudo":
        return interp(zf(2*np.pi*np.arange(n)/n))
    m = 1024                                          # 弧長で等間隔（mondai980.koutouka）
    t = 2*np.pi*np.arange(m)/m
    k = np.fft.fftfreq(m, 1/m)
    k[m//2] = 0
    F = np.fft.fft(np.abs(np.fft.ifft(1j*k*np.fft.fft(zf(t)))))/m
    L = F[0].real
    j = np.r_[1:200]

    def per(x, d):
        return (np.exp(1j*np.outer(x, j))*(F[j]/(1j*j) if d == 0 else F[j])).sum(1).real*2
    s0 = per(np.zeros(1), 0)[0]
    x = 2*np.pi*np.arange(n)/n
    g = x.copy()
    for _ in range(12):
        x = x - (L*x + per(x, 0) - s0 - L*g)/(L + per(x, 1))
    assert np.abs(L*x + per(x, 0) - s0 - L*g).max() < 1e-13
    return interp(zf(x))


# ---------------- 場 ----------------
def y_random(c, N, seed=SEED):
    act = Y.layout(Y.Curve(c, N))
    rng = np.random.default_rng(seed)
    n = int(act["L"].sum()) + int(act["H"].sum())
    return np.r_[rng.standard_normal(n)/N, rng.standard_normal(2)]


def y_uniform(c, N, U):
    """両相とも一様な流れ U：L は 1 次の ψ、H は定数の 2 列"""
    act = Y.layout(Y.Curve(c, N))
    A, B = np.nonzero(act["L"])
    assert not any(q.min() == 0 and q.max() == N - 1 for q in (A, B)), "滴の節点が箱の縁で回る"
    return np.r_[(U[0]*B - U[1]*A)/N, np.zeros(int(act["H"].sum())), U]


def read(c, y, N, **kw):
    return Y.read_state(c, y, N, RHO, **kw)


def V_of(res, c):
    return res["E"] + GAM*(Y.length(c) - 2*math.sqrt(math.pi*Y.area_quad(c)))


def green_row(no, name, res, c):
    diff, tol, _ = Y.green_check(res, RHO, V_of(res, c))
    row(no, diff <= tol, "外からの照らし " + name, "差 %.2e 許し %.2e" % (diff, tol))


# ---------------- 8 節 ----------------
def t1():
    N = 48
    c, straight = square(N)
    res = read(c, y_random(c, N), N)
    cv = res["st"].cv
    cells = []
    for q in res["cells"]:
        segs = {int(math.floor((0.5*(a + b)) % cv.Nc)) for a, b in zip(cv.sg, np.r_[cv.sg[1:], cv.sg[0] + cv.Nc])
                if tuple(int(math.floor(cv.ev(0.5*(a + b), k)*N)) for k in (0, 1)) == q["cell"]}
        if segs and segs <= straight:
            cells.append(q)
    row(1, len(cells) > 0, "直線の区間だけのセルの数", str(len(cells)))
    m2 = 0.0
    for q in cells:
        for _, _, _, xa, xb, pc, rc in q["branches"]:
            m2 = max(m2, Y.mk_bounds(pc, rc, xa, xb)[0])
    row(1, m2 <= 1e-6, "M2 = 0（丸めまで）", "%.2e" % m2)
    b = max((q["beta"] for q in cells), default=math.inf)
    row(1, b <= 1e-9, "β = 0（丸めまで）", "%.2e" % b)
    d = max((abs(q["delta"])/q["Sa"] for q in cells), default=math.inf)
    row(1, d <= 1e-11, "δ_T = 0（S に対する比）", "%.2e" % d)
    green_row(9, "角の丸い形・乱数", res, c)


def t2(kz):
    N, U = 24, np.array([0.8, 0.6])
    for name, c in (("角の丸い形", square(48)[0]), ("円", circle(24)), ("980 の形", shape980(24, kz))):
        N = 3*len(c)//2
        res = read(c, y_uniform(c, N, U), N)
        V = V_of(res, c)
        A = Y.area_quad(c)
        want = 0.5*float(U @ U)*(RHO["L"] - RHO["H"])*(res["areaL"] - A)
        HG = Y.green(res["st"], RHO)
        got = sum(q["delta"] for q in res["cells"])
        tol = res["eps_sute"] + res["eps_maru"] + 1e-10*V
        row(2, abs(got - want) <= tol, "Σδ_T = 面積の式 " + name, "Σδ %.6e 式 %.6e 許し %.1e" % (got, want, tol))
        row(2, abs((res["E"] - HG) - want) <= tol, "E+ − H^G = 面積の式 " + name, "%.6e" % (res["E"] - HG))
        h = 1.0/N
        S0 = 0.5*(RHO["L"] + RHO["H"])*h*h*float(U @ U)
        # (イ) の S_T。限りの行の広げが掛かったセルは除く
        S = [q["S"] for q in res["cells"] if q["used"]["m2"] + q["used"]["m3"] == 0]
        row(2, len(S) > 0 and max(abs(s/S0 - 1) for s in S) <= 1e-10, "(イ) の S_T " + name, "セル %d / %d" % (len(S), len(res["cells"])))
        green_row(9, name + "・一様", res, c)


def forms(kz):
    return (("角の丸い形", square(48)[0]), ("円", circle(24)), ("980 の形", shape980(24, kz)))


def t345(kz, only):
    for name, c in forms(kz):
        N = 3*len(c)//2
        y = y_random(c, N)
        res = read(c, y, N)
        cv = res["st"].cv
        if "3" in only:
            bad = []
            for q in res["cells"]:
                cap = min(1.0, q["J"]*q["theta"]) if q["J"] else 0.0
                slack = 1e-10*q["J"]*q["Sa"]
                # S の広げを除く：両側とも同じ S_T で比べ、β と min(1, Jθ) を比べる
                if not (abs(q["delta"]) <= q["S"]*q["beta"] + slack and q["beta"] <= cap*(1 + 1e-12) + 1e-300 and cap <= 1):
                    bad.append(q["cell"])
            row(3, not bad, "|δ| ≤ SΣβ ≤ min(1,Jθ)S ≤ S " + name, "外れ %d / %d %s" % (len(bad), len(res["cells"]), bad[:3]))
            row(3, not res["bad"], "4 節の照らし " + name, str(res["bad"][:2]))
            green_row(9, name + "・乱数", res, c)
        if "4" in only:
            d50 = np.array([q["delta"] for q in res["cells"]])
            d60 = np.array([Y.cell_read(res["st"], q["cell"], RHO, n_int=60, bounds=False)["delta"] for q in res["cells"]])
            d4 = np.array([Y.cell_read(res["st"], q["cell"], RHO, n_int=4, bounds=False)["delta"] for q in res["cells"]])
            em = res["eps_maru"]
            row(4, np.abs(d50 - d60).max() <= em, "50 点 = 60 点 " + name, "%.2e ≤ %.2e" % (np.abs(d50 - d60).max(), em))
            row(4, np.abs(d50 - d4).max() > em, "4 点はずれる " + name, "%.2e > %.2e" % (np.abs(d50 - d4).max(), em))
        if "5" in only:
            worst, n = 0.0, 0
            for q in res["cells"]:
                for _, _, _, xa, xb, pc, rc in q["branches"]:
                    B = Y.mk_bounds(pc, rc, xa, xb)
                    x = np.linspace(xa, xb, 1000)
                    p1, p2, p3, p4 = [P.polyval(x, P.polyder(pc, k)) for k in (1, 2, 3, 4)]
                    r1, r2, r3, r4 = [P.polyval(x, P.polyder(rc, k)) for k in (1, 2, 3, 4)]
                    with np.errstate(divide="ignore", invalid="ignore"):
                        X2 = (r2*p1 - r1*p2)/p1**3
                        A = r3*p1**2 - 3*r2*p1*p2 - r1*p3*p1 + 3*r1*p2**2
                        X3 = A/p1**5
                        dA = r4*p1**2 - r3*p1*p2 - 4*r2*p1*p3 - r1*p4*p1 + 5*r1*p2*p3
                        X4 = (dA*p1 - 5*A*p2)/p1**7
                    for bound, X in zip(B, (X2, X3, X4)):
                        if math.isfinite(bound):
                            n += 1
                            worst = max(worst, float(np.abs(X).max())/(bound*(1 + 1e-9) + 1e-9))
            row(5, n > 0 and worst <= 1, "限り ≥ 標本の最大 " + name, "有限の限り %d、比の最大 %.3f" % (n, worst))


def thin(N):
    """細い楕円（試し 6・9）：両端の縦の接線のセルで、上下の弧がセルの中に長く残る"""
    h = 1.0/N
    return ellipse(N, 0.25, 0.35*h, 0.5 + 0.31*h + 1j*(12.5*h + 0.01*h))


def t6():
    # 円は、向きを逆にすると弧がすぐセルを出て、極値に触れる I が短い。δ_T の行は参考に出すだけで、判じるのは細い楕円
    t6_shape("円", circle(24), judge_delta=False)
    t6_shape("細い楕円", thin(24), judge_delta=True)


def t6_shape(name, c, judge_delta):
    N = 24
    res = read(c, y_random(c, N), N)
    cv = res["st"].cv
    # 縦の接線（x の極値）：区間の中の物と、節点の上の物
    sig = [m[0] + m[1] for m in cv.mono[0] if m[1] > 0]
    sig += [float(j) for j in range(cv.Nc) if cv.ev(j - 0.01, 0, 1)*cv.ev(j + 0.01, 0, 1) < 0]
    cells = sorted({(int(math.floor(cv.ev(s, 0)*N)), int(math.floor(cv.ev(s, 1)*N))) for s in sig})
    found = [(q, Y.cell_read(res["st"], q["cell"], RHO, gyaku=(q["cell"],), check_simple=False)) for q in res["cells"] if q["cell"] in cells]
    row(6, len(found) > 0, "縦の接線を含むセル " + name, str(len(found)))
    for q, r in found:
        h = 1.0/N
        hz, oc, o0, o1, i0, i1, ivs = cv.intervals(r["cell"], (r["cell"],))
        hit, longest = 0, 0.0
        ok = True
        for a, b in ivs:
            for m in cv.covering(oc, 0.5*(a + b)):
                x = float(cv.at(m, oc, 0.5*(a + b))[1][0])
                if not (i0 < x < i1):
                    continue
                xa, xb = sorted(float(cv.at(m, oc, v)[0][0]) for v in (a, b))
                pc, rc = cv.polys[m[0], oc], cv.polys[m[0], 1 - oc]
                d = np.abs(P.polyval(np.array([xa, xb]), P.polyder(pc))).min()
                if d < 1e-5:             # 極値に触れる I
                    hit += 1
                    l = b - a
                    longest = max(longest, l/h)
                    bs = [v for v, _ in Y.rows(Y.mk_bounds(pc, rc, xa, xb), l, h)]
                    td = Y.daen(pc, rc, float(cv.at(m, oc, 0.5*(a + b))[0][0]), 0.5*(a + b), l)
                    bs.append(l/h*float(td.min()))
                    ok = ok and min(bs) >= l/h
        row(6, hit > 0 and ok, "極値に触れる I は β = ℓ/h %s セル %s" % (name, r["cell"]), "I %d" % hit)
        floor = 1e-10*r["J"]*r["Sa"]
        info = "%.2e（正の向き %.2e、丸めの余裕 %.2e、極値に触れる I の最長 %.4f h）" % (r["delta"], q["delta"], floor, longest)
        if judge_delta:
            row(6, abs(r["delta"]) > floor, "向きを逆にした δ_T は 0 でない " + name, info)
        else:
            print("参考 6 向きを逆にした δ_T %s %s" % (name, info), flush=True)


def fake_run(d, c, y, N, M=2, ten=256, drop_state=None, short_y=None):
    name = "MA_l_%d_1" % N
    out = os.path.join(d, name)
    os.makedirs(out)
    res = read(c, y, N)
    head = dict(name=name, ten=ten, hyou="h"*64, sha256={"x.py": "0"*64}, N=N, Nc=len(c), M=M, SGM=GAM, rL=RHO["L"], rH=RHO["H"])
    L0 = Y.length(c)
    with open(os.path.join(out, "log"), "w") as f:
        f.write(json.dumps(dict(head=head)) + "\n")
        f.write(json.dumps(dict(rec=dict(k=0))) + "\n")
        for k in range(1, M + 1):
            f.write(json.dumps(dict(rec=dict(k=k, bad_w=0.0, E_step=dict(before=res["E"]), kn=dict(L0=L0)))) + "\n")
        f.write(json.dumps(dict(done=True, E_next=[res["E"], res["E"]])) + "\n")
    for k in range(M + 1):
        if k != drop_state:
            np.savez(os.path.join(out, "s_%03d.npz" % k), c1=c, y1=y[:short_y] if (short_y and k == 1) else y, cells=np.zeros(2, int))
    return out, res


def run_read(out, tasu=None):
    return Y.read_run(out, "h"*64, {"x.py": "0"*64}, tasu)


def t7():
    N = 24
    c = circle(N)
    y = y_random(c, N)
    with tempfile.TemporaryDirectory(prefix="y1105b_") as d:
        for i, (name, kw) in enumerate((("素のまま（読める）", {}), ("節点を 1 つ消す", dict(short_y=-1)), ("ten = 64", dict(ten=64)), ("状態を 1 つ抜く", dict(drop_state=1)))):
            out, _ = fake_run(os.path.join(d, str(i)), c, y, N, **kw)
            r = run_read(out)
            want = "読めた" if not kw else "INVALID"
            row(7, r["status"] == want, name, "%s %s" % (r["status"], r.get("why", "")))


def t8():
    N, U = 24, np.array([0.8, 0.6])
    c = circle(N)
    with tempfile.TemporaryDirectory(prefix="y1105b_") as d:
        out, res = fake_run(d, c, y_uniform(c, N, U), N)
        r = run_read(out)
        if r["status"] != "読めた":
            row(8, False, "素の読み", r.get("why", ""))
            return
        V = r["V"]
        s = r["D0_V"] + r["DM_V"]
        row(8, s <= 1/25000, "足す前の D0 + Dk ≤ V/25000", "%.3e" % s)
        for add, want in ((2e-4, "言えない"), (5e-5, "差は線の内")):
            q = run_read(out, {2: (0, add*V)})
            row(8, q.get("word_end") == want, "δ_T に %.0e V を足す" % add, "%s（D_M/V %.3e）" % (q.get("word_end"), q.get("DM_V", math.nan)))


def t9():
    N = 24
    h = 1.0/N
    c = thin(N)
    res = read(c, y_random(c, N), N)
    J = max(q["J"] for q in res["cells"])
    row(9, J >= 2, "弧が 2 回通るセル", "J の最大 %d" % J)
    row(9, not res["bad"], "4 節の照らし 細い楕円", str(res["bad"][:2]))
    green_row(9, "細い楕円（2 回通る・縦の接線）・乱数", res, c)
    for name, c in (("円", circle(N)), ("細い楕円", c)):
        res = read(c, y_random(c, N), N)
        cv = res["st"].cv
        V = V_of(res, c)
        HG = Y.green(res["st"], RHO)
        base = sum(q["delta"] for q in res["cells"])
        tol = res["eps_sute"] + res["eps_maru"] + 1e-10*V
        out, n, moved = 0, 0, 0.0
        for q in res["cells"]:
            cell = q["cell"]
            hz, oc, o0, o1, i0, i1, ivs = cv.intervals(cell)
            # 弧が内側の辺 i0・i1 を横切る点の、外側の座標
            for s in cv.sg:
                v, o = float(cv.ev(s, 1 - oc)), float(cv.ev(s, oc))
                if min(abs(v - i0), abs(v - i1)) < 1e-12 and o0 + 1e-9 < o < o1 - 1e-9:
                    r = Y.cell_read(res["st"], cell, RHO, otosu=(cell, o), bounds=False)
                    n += 1
                    out += abs((res["E"] - HG) - (base - q["delta"] + r["delta"])) > tol
                    moved = max(moved, abs(r["delta"] - q["delta"]))
        print("参考 9 %s 落とした時の Σδ の動きの最大 %.2e、照らしの許し %.2e、Σ|δ| %.2e、|Σδ| %.2e" % (name, moved, tol, sum(abs(q["delta"]) for q in res["cells"]), abs(base)), flush=True)
        row(9, out > 0, "切れ目を 1 つ落とすと外れる " + name, "外れた %d / 試した %d" % (out, n))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kazu", required=True)
    ap.add_argument("--mem-gb", type=float, default=4.0)
    ap.add_argument("--only", default="1,2,3,4,5,6,7,8,9")
    a = ap.parse_args()
    Y.set_mem(a.mem_gb)
    with open(a.kazu) as f:
        kz = json.load(f)
    only = a.only.split(",")
    t0 = time.time()
    steps = [("1", t1), ("2", lambda: t2(kz)), ("345", lambda: t345(kz, only)), ("6", t6), ("7", t7), ("8", t8), ("9", t9)]
    for key, fn in steps:
        if not set(key) & set(only):
            continue
        t = time.time()
        try:
            fn()
        except Exception as e:
            row(key, False, "例外", "%s: %s" % (type(e).__name__, str(e)[:300]))
        print("秒 %s %.1f" % (key, time.time() - t), flush=True)
    N = 48
    c = shape980(N, kz)
    y = y_random(c, N)
    t = time.time()
    read(c, y, N)
    print("格子 48 の 1 状態の秒 %.2f" % (time.time() - t))
    print("全部の秒 %.1f" % (time.time() - t0))
    print("NG の数 %d %s" % (len(NG_ROWS), NG_ROWS))
    return 1 if NG_ROWS else 0


if __name__ == "__main__":
    sys.exit(main())
