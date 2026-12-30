"""#1105 段 2（書き手 A）：固定の表の 8 節の試し（作った状態だけ。本物の状態は開かない）。標準の部品と numpy だけ。
    python3 -I tameshi.py --work 空の置き場 [--only 1,2,...]
出力：試しごとに「tameshi k OK|NG 訳」、最後に「result OK|NG」。"""
import argparse, json, math, os, shutil, sys, time, traceback
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import yomi as Y

RHO = dict(L=1.0, H=1e-3)
GAM = 0.1
HYOU = "0"*64
DAIHON = {"fake.py": "1"*64}
R0 = 0.26


def interp(z):
    """点 z を通る曲線の係数"""
    n = len(z)
    A = np.zeros((n, n))
    for p in range(n):
        for a in range(6):
            A[p, (p + a - 2) % n] += Y.F[0, a]
    return np.linalg.solve(A, z)


def centre(N):
    return complex(0.5 + 0.31/N, 0.5 + 0.17/N)


def circle(N):
    n = 2*N//3
    return interp(centre(N) + R0*np.exp(2j*np.pi*np.arange(n)/n))


def katachi(N):
    """980 の始めの形（kotei980.json の M.katachi、弧長で等間隔、1 点めは角度 0）"""
    ka = [[2, 0.05, 0.3], [3, 0.03, 1.1]]
    q0 = 1/math.sqrt(1 + sum(a*a for _, a, _ in ka)/2)
    zf = lambda t: centre(N) + R0*q0*(1 + sum(a*np.cos(m*(t - p)) for m, a, p in ka))*np.exp(1j*t)
    m, n = 1024, 2*N//3
    t = 2*np.pi*np.arange(m)/m
    k = np.fft.fftfreq(m, 1/m)
    k[m//2] = 0
    sp = np.fft.fft(np.abs(np.fft.ifft(1j*k*np.fft.fft(zf(t)))))/m
    L, j = sp[0].real, np.arange(1, 200)

    def per(q, d):
        return (np.exp(1j*np.outer(q, j))*(sp[j]/(1j*j) if d == 0 else sp[j])).sum(1).real*2
    s0 = per(np.zeros(1), 0)[0]
    g = 2*np.pi*np.arange(n)/n
    q = g.copy()
    for _ in range(12):
        q = q - (L*q + per(q, 0) - s0 - L*g)/(L + per(q, 1))
    assert np.abs(L*q + per(q, 0) - s0 - L*g).max() < 1e-12
    return interp(zf(q))


def square(N):
    """辺の上に係数を等間隔に置いた、角の丸い閉曲線（反時計回り、0.1 rad 傾ける）。N = 36、Nc = 24"""
    s, m = 0.22, 2*N//3//4
    cor = [-s - 1j*s, s - 1j*s, s + 1j*s, -s + 1j*s]
    z = [a + (b - a)*t/m for a, b in zip(cor, cor[1:] + cor[:1]) for t in range(m)]
    return centre(N) + np.exp(0.1j)*np.array(z)


def thin(N):
    """1 つのセルを弧が 2 回通る細い楕円"""
    n = 2*N//3
    t = 2*np.pi*np.arange(n)/n
    return interp(complex(0.5 + 0.31/N, 12.5/N) + 0.24*np.cos(t) + 0.012j*np.sin(t))


def tip(N):
    """右の端が尖った楕円（試し 6）。中心の高さは行の真ん中。極値に触れる I が行の縁で短く切れない"""
    n = 2*N//3
    t = 2*np.pi*np.arange(n)/n
    return interp(complex(0.5 + 0.31/N, 12.5/N) + 0.26*np.cos(t) + 0.10j*np.sin(t))


def layout_of(c, N):
    cv = Y.Curve(c, N)
    assert cv.area() > 0, "曲線が反時計回りでない"
    return cv, Y.layout(cv)


def uniform(c, N, U):
    cv, lay = layout_of(c, N)
    y = np.zeros(lay["ndof"])
    lut = lay["lut"]["L"]
    for a, b in zip(*np.nonzero(lut >= 0)):
        y[lay["off"]["L"] + lut[a, b]] = (U[0]*b - U[1]*a)/N
    y[-2:] = U
    return y


def noise(c, N, seed, amp=1e-3):
    _, lay = layout_of(c, N)
    return amp*np.random.default_rng(seed).standard_normal(lay["ndof"])


def vee(q):
    E, area = Y.energy_points(q["cv"], q["fld"], q["cuts"], RHO)
    V = E + GAM*(Y.L_disc(q["cv"]) - 2*math.sqrt(math.pi*q["cv"].area()))
    return V, E, area


STATES = {}


def state(key):
    """作った状態（名、N、係数、y）"""
    if key not in STATES:
        N = 36 if key.startswith("square") else 24
        c = dict(square=square, circle=circle, katachi=katachi, thin=thin, tip=tip)[key.split("_")[0]](N)
        # _big：速さが問題の大きさ（|u| が 0.1 の桁）の乱数の場。_noise はその 1/30
        y = (uniform(c, N, (0.6, 0.35)) if key.endswith("_u")
             else noise(c, N, 1105, 3e-2 if key.endswith("_big") else 1e-3))
        STATES[key] = (N, c, y)
    return STATES[key]


READ = {}


def read(key):
    if key not in READ:
        N, c, y = state(key)
        READ[key] = Y.read_state(c, y, N, RHO, keep=True)
    return READ[key]


def t1():
    q = read("square_noise")
    cv = q["cv"]
    c = cv.c
    lin = {j for j in range(cv.Nc) if np.abs(np.diff(c[(j + np.arange(-2, 4)) % cv.Nc], 2)).max() < 1e-13}
    cnt = 0
    for cell, r in q["cells"].items():
        if not r["detail"] or any(d["j"] not in lin for d in r["detail"]):
            continue
        cnt += 1
        M2 = max(d["M"][2] for d in r["detail"])
        assert M2 < 1e-9, ("M2", cell, M2)
        assert r["sumbeta"] < 1e-9, ("beta", cell, r["sumbeta"])
        assert abs(r["delta"]) <= 1e-10*r["J"]*r["S_a"], ("delta", cell, r["delta"], r["S_a"])
    assert cnt > 0 and lin, "直線の区間だけのセルが無い"
    return "cells=%d linear_segments=%d" % (cnt, len(lin))


def t2():
    U = (0.6, 0.35)
    u2 = U[0]**2 + U[1]**2
    out = []
    for key in ("square_u", "circle_u", "katachi_u"):
        N = state(key)[0]
        q = read(key)
        _, _, area = vee(q)
        want = 0.5*u2*(RHO["L"] - RHO["H"])*(area["L"] - q["cv"].area())
        tol = q["eps_sute"] + q["eps_maru"] + 1e-13
        assert abs(q["sum_delta"] - want) <= tol, (key, q["sum_delta"], want, tol)
        Si = 0.5*(RHO["L"] + RHO["H"])*u2/N**2
        worst = max(abs(r["S_i"]/Si - 1) for r in q["cells"].values())
        assert worst < 1e-10, (key, "S(イ)", worst)
        out.append("%s delta=%.3e want=%.3e diff=%.1e tol=%.1e" % (key, q["sum_delta"], want, abs(q["sum_delta"] - want), tol))
    return "; ".join(out)


def t3():
    out = []
    for key in ("square_noise", "circle_noise", "katachi_noise"):
        q = read(key)
        for cell, r in q["cells"].items():
            jt = min(1.0, r["J"]*r["theta"])
            assert abs(r["delta"]) <= r["S"]*r["sumbeta"] + 1e-10*r["J"]*r["S_a"], (key, cell, "delta")
            assert r["sumbeta"] <= jt*(1 + 1e-10) + 1e-15 and jt <= 1, (key, cell, "beta", r["sumbeta"], jt)
        out.append("%s cells=%d" % (key, len(q["cells"])))
    return "; ".join(out)


def t4():
    out = []
    for key in ("square_noise", "circle_noise", "katachi_noise"):
        N, c, y = state(key)
        q = read(key)
        d60 = Y.read_state(c, y, N, RHO, n_exact=60, kagiri=False)
        d4 = Y.read_state(c, y, N, RHO, n_exact=4, kagiri=False)
        a = max(abs(d60["cells"][k]["delta"] - r["delta"]) for k, r in q["cells"].items())
        b = max(abs(d4["cells"][k]["delta"] - r["delta"]) for k, r in q["cells"].items())
        assert a <= q["eps_maru"], (key, "60", a, q["eps_maru"])
        assert b > q["eps_maru"], (key, "4 点がずれない", b, q["eps_maru"])
        out.append("%s d60=%.1e d4=%.1e eps=%.1e" % (key, a, b, q["eps_maru"]))
    return "; ".join(out)


def t5():
    P = np.polynomial.polynomial
    n, worst = 0, 0.0
    for key in ("square_noise", "circle_noise", "katachi_noise"):
        for cell, r in read(key)["cells"].items():
            for d in r["detail"]:
                xi = np.linspace(d["lo"], d["hi"], 1000)
                x1, x2, x3, x4 = (P.polyval(xi, P.polyder(d["p"], k)) for k in (1, 2, 3, 4))
                y1, y2, y3, y4 = (P.polyval(xi, P.polyder(d["r"], k)) for k in (1, 2, 3, 4))
                X1 = y1/x1
                X2 = (y2 - X1*x2)/x1**2
                X3 = (y3 - 3*X2*x1*x2 - X1*x3)/x1**3
                X4 = (y4 - 6*X3*x1**2*x2 - X2*(3*x2**2 + 4*x1*x3) - X1*x4)/x1**4
                for k, X in ((2, X2), (3, X3), (4, X4)):
                    if math.isfinite(d["M"][k]):
                        s = float(np.abs(X).max())
                        # 標本の側の丸めの許し（直線の区間では両方とも 0 に近い）
                        assert s <= d["M"][k]*(1 + 1e-8) + 1e-7, (key, cell, k, s, d["M"][k])
                        worst = max(worst, s/(d["M"][k] + 1e-7))
                        n += 1
    assert n > 0
    return "compared=%d max_sample_over_bound=%.6f" % (n, worst)


def t6():
    N, c, y = state("tip_noise")
    cv = Y.Curve(c, N)
    sig = np.linspace(0, cv.Nc, 200000, endpoint=False)
    z = cv.z(sig)
    m = int(np.argmax(z.real))
    xmax = float(cv.ext[0].max())
    cell = (int(z[m].real*N), int(z[m].imag*N))
    cuts = Y.step_cuts(cv)
    assert cuts["cut"][cell] is True, "もとの向きが横の線でない"
    q = Y.read_state(c, y, N, RHO, force_dir={cell: False}, keep=True)
    r = q["cells"][cell]
    touch = [d for d in r["detail"] if abs(d["b"] - xmax) < 1e-9]
    assert touch, "極値に触れる I が無い"
    assert max(d["ell"] for d in touch)*N >= 0.05, ("前提：極値に触れる I が短い", [d["ell"]*N for d in touch])
    for d in touch:
        # 根の丸め（平らな所で 1e-8 ほど）で限りが有限の大きい数になる事が在るので、「使えない」= β_I の上の ℓ/h 以上
        assert all(v[0] >= d["ell"]*N for v in d["rows"].values()), ("行が使えている", d["rows"])
    assert abs(r["delta"]) > 1e-8*r["S"], ("delta が 0", r["delta"], r["S"])
    assert r["sumbeta"] >= touch[0]["ell"]*N - 1e-12
    return "cell=%s I_touch=%d delta_over_S=%.2e" % (cell, len(touch), r["delta"]/r["S"])


def write_run(path, c, N, ys, ten=256, skip=()):
    """作った走り（M = len(ys) - 1）。記録の E と L は、この台本の値（道の通りの試し）"""
    if os.path.exists(path):
        shutil.rmtree(path)
    os.makedirs(path)
    cv = Y.Curve(c, N)
    q = Y.read_state(c, ys[0], N, RHO, kagiri=False)
    E = Y.energy_points(cv, q["fld"], q["cuts"], RHO)[0]
    M = len(ys) - 1
    with open(path + "/log", "w") as fh:
        head = dict(name="fake", N=N, M=M, rL=RHO["L"], rH=RHO["H"], SGM=GAM, ten=ten, hyou=HYOU, sha256=DAIHON)
        fh.write(json.dumps(dict(head=head)) + "\n")
        fh.write(json.dumps(dict(rec=dict(k=0, area=cv.area()))) + "\n")
        for k in range(1, M + 1):
            fh.write(json.dumps(dict(rec=dict(k=k, bad_w=0.0, E_step=dict(before=E), kn=dict(L0=Y.L_disc(cv))))) + "\n")
        fh.write(json.dumps(dict(done=True, E_next=[E, E])) + "\n")
    for k, y in enumerate(ys):
        if k not in skip:
            np.savez("%s/s_%03d.npz" % (path, k), c1=c, y1=y, cells=np.zeros(2, int))


def t7(work):
    N, c, y = state("katachi_u")
    d = work + "/run7"
    run = lambda: Y.read_run(d, HYOU, DAIHON)
    write_run(d, c, N, [y, y])
    base = run()
    assert base["status"] == "読めた", base
    out = []
    for name, kw, word in (("node", dict(ys=[y, np.delete(y, 5)]), "y1 の長さ"), ("ten", dict(ys=[y, y], ten=64), "ten"),
                           ("state", dict(ys=[y, y], skip=(1,)), "状態が欠けている")):
        write_run(d, c, N, **kw)
        r = run()
        assert r["status"] == "INVALID" and word in r["why"], (name, r.get("status"), r.get("why"))
        out.append(name + "=INVALID")
    return " ".join(out)


def t8(work):
    N, c, _ = state("katachi_u")
    y = uniform(c, N, (1e-3, 0.0))
    d = work + "/run8"
    write_run(d, c, N, [y, y])
    base = Y.read_run(d, HYOU, DAIHON)
    assert base["status"] == "読めた", base
    V = base["V"]
    s = base["steps"]
    assert s[0]["D_raw"] + s[1]["D_raw"] <= V/25000, ("前提 D_0 + D_k ≤ V/25000 が成らない", s[0]["D"], s[1]["D"])
    cell = sorted(Y.step_cuts(Y.Curve(c, N))["cut"])[0]
    got = []
    for add, want in ((2*V/1e4, "言えない"), (V/2e4, "差は線の内")):
        r = Y.read_run(d, HYOU, DAIHON, bump={1: {cell: add}}, green=False)
        assert r["status"] == "読めた" and r["word_end"] == want and r["word_all"] == want, (add/V, r)
        got.append("+%.1e V -> %s" % (add/V, want))
    return "base D0/V=%.1e D1/V=%.1e; " % (s[0]["D"], s[1]["D"]) + "; ".join(got)


def t9():
    out = []
    # 外からの照らしは、作った状態の全部で見る
    for key in ("square_u", "circle_u", "katachi_u", "square_noise", "circle_noise", "katachi_noise", "thin_noise",
                "tip_noise", "katachi_big", "thin_big", "circle_big"):
        q = read(key)
        V, _, _ = vee(q)
        g = Y.green_check(q, RHO, V)
        assert g["ok"], (key, "Green", g["res"], g["tol"])
        out.append("%s res=%.1e tol=%.1e" % (key, g["res"], g["tol"]))
    assert max(r["J"] for r in read("thin_noise")["cells"].values()) >= 2, "弧が 2 回通るセルが無い"
    # 切れ目を落とす負の対照は、_big で見る（許し 1e-10 V は場の大きさに比例せず、表面の分が下に残る）
    for key in ("katachi_big", "thin_big", "circle_big"):
        q = read(key)
        V, _, _ = vee(q)
        g = Y.green_check(q, RHO, V)
        cv, h = q["cv"], 1.0/q["cv"].N
        tried = bad = 0
        big = 0.0
        for cell, horiz in sorted(q["cuts"]["cut"].items()):
            d, o0, o1, i0, i1 = Y.cell_box(cell, horiz, h)
            for edge in (i0, i1):
                for v in cv.cross(1 - d, edge):
                    if not o0 + 1e-9 < v < o1 - 1e-9:
                        continue
                    r = Y.cell_read(cv, q["fld"], q["cuts"], RHO, cell, horiz, drop=float(v), kagiri=False)
                    new = q["sum_delta"] - q["cells"][cell]["delta"] + r["delta"]
                    tried += 1
                    res = abs((g["E"] - g["H"]) - new)
                    bad += res > g["tol"]
                    big = max(big, res/g["tol"])
        assert tried > 0 and bad > 0, (key, "切れ目を落としても外れない", tried, bad, "max res/tol", big)
        out.append("%s drop=%d/%d max_res/tol=%.1e" % (key, bad, tried, big))
    return "; ".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--only", default="1,2,3,4,5,6,7,8,9")
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    tests = {"1": t1, "2": t2, "3": t3, "4": t4, "5": t5, "6": t6, "7": lambda: t7(a.work), "8": lambda: t8(a.work), "9": t9}
    ng = 0
    for k in a.only.split(","):
        t0 = time.time()
        try:
            print("tameshi %s OK %s [%.0f s]" % (k, tests[k](), time.time() - t0), flush=True)
        except Exception as e:
            ng += 1
            tb = traceback.extract_tb(e.__traceback__)[-1]
            print("tameshi %s NG %s: %s (line %d) [%.0f s]" % (k, type(e).__name__, str(e)[:600], tb.lineno, time.time() - t0), flush=True)
    for d in ("run7", "run8"):
        shutil.rmtree(a.work + "/" + d, ignore_errors=True)
    print("result %s (NG %d)" % ("NG" if ng else "OK", ng))
    return 1 if ng else 0


if __name__ == "__main__":
    sys.exit(main())
