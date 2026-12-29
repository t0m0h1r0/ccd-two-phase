# V_978_en: 円の模型の 1 歩の次数。模型 y=a q(c), q=(cos c, sin c), c'=a, a'=-c, c(0)=0, a(0)=1, T=1。
# 解は c=sin t, a=cos t。各形は R^2 の拘束の式をそのまま残差にして Newton で解く（閉じた形に直さない）。mpmath 40 桁。
from mpmath import mp, mpf, cos, sin, sqrt, log, matrix, lu_solve

mp.dps = 40
TOL = mpf("1e-32")

def q(c):
    return (cos(c), sin(c))

def dot(u, v):
    return u[0] * v[0] + u[1] * v[1]

def vec(a, c):
    return (a * cos(c), a * sin(c))

def newton(F, x0):
    x = list(x0)
    h = mpf("1e-20")
    for _ in range(30):
        r = F(x)
        n = len(x)
        J = matrix(n, n)
        for j in range(n):
            xp = list(x)
            xp[j] += h
            rp = F(xp)
            for i in range(n):
                J[i, j] = (rp[i] - r[i]) / h
        d = lu_solve(J, matrix(r))
        x = [x[i] - d[i] for i in range(n)]
        if max(abs(d[i]) for i in range(n)) < TOL:
            return x
    raise RuntimeError("no convergence")

# D: ノート 190 の 7 節。点は 1 つで動かない（X=x, Theta=恒等）、面積の拘束は無い（lambda=0）。
#    Z(c)=span q(c)、K*(c)y=q(c).y、力は L=c^2/2 の離散勾配 gbar=(c0+c1)/2（ext=False）。
#    ext=True は対照: 力を外力 f_m=-(予測の c) q_m として入れる。
def D(c0, a0, t, ext=False):
    y0 = vec(a0, c0)
    cm = c0 + t / 2 * dot(q(c0), y0)          # 7 節の 1
    qm = q(cm)

    def F(x):                                   # 7 節の 4: 未知 (alpha, c1)、y_m=alpha q_m
        al, c1 = x
        ym = (al * qm[0], al * qm[1])
        g = cm if ext else (c0 + c1) / 2
        stage = dot((ym[0] - y0[0], ym[1] - y0[1]), qm) + t / 2 * g * dot(qm, qm)
        curve = c1 - c0 - t * dot(qm, ym)
        return [stage, curve]

    al, c1 = newton(F, [a0, c0 + t * a0])
    ym = vec(al, cm)
    w = (2 * ym[0] - y0[0], 2 * ym[1] - y0[1])
    return c1, dot(w, q(c1))                    # 7 節の 7: Z_1 への直交射影

# C: 独立座標 (c,a) の陰的中点
def C(c0, a0, t):
    c1, a1 = newton(lambda x: [x[0] - c0 - t * (a0 + x[1]) / 2,
                               x[1] - a0 + t * (c0 + x[0]) / 2], [c0 + t * a0, a0 - t * c0])
    return c1, a1

# B の読み（提案は式を書いていない）: 両端は拘束の上、速度の式は中点 q((c0+c1)/2) の向き、力の c は端の平均。
#   B1: c の式の速度は端の平均 (y0+y1)/2 の中点成分。 B2: c の式は (a0+a1)/2。
def B(c0, a0, t, kind):
    def F(x):
        c1, a1 = x
        qm = q((c0 + c1) / 2)
        y0, y1 = vec(a0, c0), vec(a1, c1)
        eq = dot((y1[0] - y0[0], y1[1] - y0[1]), qm) + t * (c0 + c1) / 2
        if kind == 1:
            rate = dot(qm, ((y0[0] + y1[0]) / 2, (y0[1] + y1[1]) / 2))
        else:
            rate = (a0 + a1) / 2
        return [eq, c1 - c0 - t * rate]
    return tuple(newton(F, [c0 + t * a0, a0 - t * c0]))

# A の読み（提案は式を書いていない）: 旧い空間の q0 のまま時間を進め、新しい空間へ射影する。
#   y* = a0 q0 - t cbar qf,  a1 = q(c1).y*
#   cbar=(c0+c1)/2。c の式 rate: 'avg'=(a0+a1)/2, 'old'=q0.(y0+y*)/2。力の向き qf: q0・q((c0+c1)/2)・q(c1)。
#   rate 'half'=a0-t*cbar/2 と力 q1 の組は、投稿の 5 節の台本を見て足した読み（P の列の数との突き合わせ用）。
def A(c0, a0, t, rate, force):
    def parts(c1):
        q0 = q(c0)
        qf = q0 if force == "q0" else q(c1) if force == "q1" else q((c0 + c1) / 2)
        g = t * (c0 + c1) / 2
        return (a0 * q0[0] - g * qf[0], a0 * q0[1] - g * qf[1])

    def F(x):
        c1, a1 = x
        ys = parts(c1)
        v = (a0 + a1) / 2 if rate == "avg" else a0 - t * (c0 + c1) / 4 if rate == "half" else dot(q(c0), ((vec(a0, c0)[0] + ys[0]) / 2,
                                                           (vec(a0, c0)[1] + ys[1]) / 2))
        return [c1 - c0 - t * v, a1 - dot(q(c1), ys)]
    return tuple(newton(F, [c0 + t * a0, a0 - t * c0]))

forms = {
    "A(rate=old,force=q0)": lambda c, a, t: A(c, a, t, "old", "q0"),
    "A(rate=old,force=qmid)": lambda c, a, t: A(c, a, t, "old", "qm"),
    "A(rate=avg,force=q0)": lambda c, a, t: A(c, a, t, "avg", "q0"),
    "A(rate=avg,force=qmid)": lambda c, a, t: A(c, a, t, "avg", "qm"),
    "A(rate=avg,force=q1)": lambda c, a, t: A(c, a, t, "avg", "q1"),
    "A(rate=half,force=q1)": lambda c, a, t: A(c, a, t, "half", "q1"),
    "B1": lambda c, a, t: B(c, a, t, 1),
    "B2": lambda c, a, t: B(c, a, t, 2),
    "C": C,
    "D": D,
    "D(ext force)": lambda c, a, t: D(c, a, t, True),
}

def E(c, a):
    return (c * c + a * a) / 2

def err(c, a, T):
    return sqrt((c - sin(T)) ** 2 + (a - cos(T)) ** 2)

def order(prev, v):
    return "   -" if prev is None or v == 0 else "%.3f" % float(log(abs(prev / v), 2))

print("== 大域 (T=1): n, 状態の誤差, 次数, E-1/2, 次数")
for name, f in forms.items():
    print(name)
    pe = pen = None
    for n in (20, 40, 80, 160, 320):
        t = mpf(1) / n
        c, a = mpf(0), mpf(1)
        for _ in range(n):
            c, a = f(c, a, t)
        e, en = err(c, a, 1), E(c, a) - mpf("0.5")
        print("  %4d  %s  %s  %s  %s" % (n, mp.nstr(e, 4), order(pe, e), mp.nstr(en, 4), order(pen, en)))
        pe, pen = e, en

print("== 局所 (厳密解の点 t0 から 1 歩): tau, |dc|, 次数, |da|, 次数, dE, 次数, dc/tau^3, da/tau^3")
for name in ("A(rate=old,force=q0)", "A(rate=avg,force=qmid)", "B1", "B2", "C", "D", "D(ext force)"):
    f = forms[name]
    for t0 in (mpf(0), mpf("0.3"), mpf("1.0")):
        print(name, "t0=", mp.nstr(t0, 3))
        p = [None, None, None]
        for k in (6, 7, 8, 9, 10):
            t = mpf(2) ** -k
            c0, a0 = sin(t0), cos(t0)
            c1, a1 = f(c0, a0, t)
            v = [c1 - sin(t0 + t), a1 - cos(t0 + t), E(c1, a1) - E(c0, a0)]
            print("  2^-%-2d %s %s  %s %s  %s %s | %s %s" % (
                k, mp.nstr(abs(v[0]), 3), order(p[0], v[0]), mp.nstr(abs(v[1]), 3), order(p[1], v[1]),
                mp.nstr(v[2], 3), order(p[2], v[2]), mp.nstr(v[0] / t ** 3, 5), mp.nstr(v[1] / t ** 3, 5)))
            p = v
    if name == "D":
        for t0 in (mpf(0), mpf("0.3"), mpf("1.0")):
            c, a = sin(t0), cos(t0)
            print("  手の展開 t0=%s: dc/tau^3=%s da/tau^3=%s" % (
                mp.nstr(t0, 3), mp.nstr(-(a / 12 + a ** 3 / 8), 5), mp.nstr(c * (mpf(1) / 12 + a * a / 8), 5)))
