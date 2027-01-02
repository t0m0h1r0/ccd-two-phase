"""#1333: 波 W・B の始めの形の固有の係数を出し、固定の紙（1333_kotei.md）の条件の式に入れて、読みの表の語を書く。歩は進めない。走りの記録・状態は読まない。
使い方：keisuu1333.py 980_dai の道  出力のファイル
        keisuu1333.py --kami  出力のファイル      （本物の関数を呼ばず、手書きの s・η・ずれで読みの表の行を確かめる）
節の番号は固定の紙の節。"""
import os, sys
sys.dont_write_bytecode = True
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = os.environ["MKL_NUM_THREADS"] = "1"      # 7 節：スレッド 1
import json, math
import numpy as np

MS = tuple(range(1, 24, 2)); I3 = MS.index(3); NOT3 = np.array([m != 3 for m in MS]); M = np.array(MS, float)
TH0, R, UU, NTH, NZ = .1, .26, math.sqrt(1.8), 8192, 250
FACT = (1 + 1e-3, 1 - 1e-3, 1 + 1e-3j, 1 - 1e-3j)
NAIBU = "内"; SOTO = "(B) の外"
OUT = []
def say(x=""): OUT.append(x)


# ---- 3 節の式と 4 節の表（数の出どころに依らない。本物も --kami もここを通る） ----
def b_side(D, sa, eps):
    """(B) の片側。D = (D0, D1, D2)、sa = |s| の片側の値"""
    E0, E1, E2 = eps*(1 + D[0]), eps*(3 + D[1]), eps*(9 + D[2]); v0 = sa*eps*R*(1 + D[0])/UU; v1 = sa*eps*R*(3 + D[1])/UU
    o = dict(E0=E0, E1=E1, E2=E2, v0=v0, v1=v1, K0=None, hidari=None, migi=None, naru=False)
    if 2*E0 < 1:
        K0 = o["K0"] = (E1 + (1 + E0)*v0)/(1 - 2*E0)
        if K0 < 1:
            o["hidari"] = (1 - 2*E0 - E2)*math.sqrt(1 - K0**2); o["migi"] = 3*E1*K0 + (1 + E0)*v1 + E1*v0/math.sqrt(1 - 2*E0)
            o["naru"] = bool(2*E0 + E2 < 1 and o["hidari"] > o["migi"])
    return o


def w2(eta, Delta):
    th = 2*np.pi*np.arange(NTH)/NTH; G = np.zeros(NTH, complex); Gd = np.zeros(NTH, complex)
    for m, e in zip(MS, eta):
        a = m*th + (3*TH0 if m % 4 == 1 else -3*TH0); G += e*np.cos(a); Gd += -m*e*np.sin(a)
    g = float(np.sqrt(np.abs(G)**2 + np.abs(Gd)**2/9).min()); S1_, S2_ = float((M*np.abs(eta)).sum()), float((M**2*np.abs(eta)).sum())
    return g, g - (math.pi/NTH)*math.sqrt(S1_**2 + S2_**2/9) - 10*(Delta[0] + Delta[1]/3)


def judge(s, start, eta, delta, ds, rho, residual, sing, eps):
    """組 1 つ。eta・delta は MS の順の 12 個。戻り：(W の語, B の語)。5 節の数を OUT に足す"""
    eta = np.asarray(eta, complex); delta = np.asarray(delta, float)
    D = [float((M**j*np.abs(eta))[NOT3].sum()) for j in (0, 1, 2)]; Delta = [float((M**j*delta)[NOT3].sum()) for j in (0, 1, 2)]
    ratio = float(sing[1]/sing[0])
    say(f"s = {complex(s)!r}   |s| = {abs(s)!r}   始め = {complex(start)!r}")
    for m, e in zip(MS, eta): say(f"eta_{m} = {complex(e)!r}   |eta| = {float(abs(e))!r}   arg = {float(np.angle(e))!r}   delta_{m} = {float(delta[MS.index(m)])!r}")
    say("D0, D1, D2 = " + ", ".join(repr(x) for x in D)); say("Delta0, Delta1, Delta2 = " + ", ".join(repr(x) for x in Delta))
    say(f"delta_s = {float(ds)!r}   rho_choku = {float(rho)!r}   residual = {float(residual)!r}   sing = {float(sing[0])!r}, {float(sing[1])!r}   sing[1]/sing[0] = {ratio!r}")
    # 2 節の使ってよい条件（NaN は外れ）
    hazure = [name for name, ok in (("residual", residual < 1e-10), ("rho_直", rho <= 1e-8), ("delta_s", ds <= 1e-8*abs(s)), ("Delta_2", Delta[2] <= 1e-6), ("sing[1]/sing[0]", ratio <= 1e-6), ("根が始めから離れ過ぎ", abs(s - start) <= .2*abs(start))) if not ok]
    if hazure:
        w = b = "言えない（道具。" + "・".join(hazure) + "）"; say("3 節の式には入れない（2 節の条件の外れ）"); return w, b
    Dp = [D[j] + 10*Delta[j] for j in (0, 1, 2)]; Dm = [max(D[j] - 10*Delta[j], 0.) for j in (0, 1, 2)]; sp, sm = abs(s) + 10*ds, abs(s) - 10*ds
    say("D+ = " + ", ".join(repr(x) for x in Dp) + "   D- = " + ", ".join(repr(x) for x in Dm) + f"   |s|+ = {sp!r}   |s|- = {sm!r}")
    # W
    w1 = Dp[0]**2 + (Dp[1]/3)**2; say(f"(W1) の左辺 = {w1!r}")
    if abs(s.imag) <= 10*ds: w = "言えない（Im s）"
    elif w1 < 1: w = NAIBU; say("(W2) は使わない（(W1) が成る）")
    else:
        g, low = w2(eta, Delta); say(f"(W2) g = {g!r}   g_低 = {low!r}")
        w = NAIBU if low > 0 else "言えない（外とは書かない。点の上の小ささだけで、同時に 0 とは分けられない）"
    # B
    waru, yoi = b_side(Dp, sp, eps), b_side(Dm, sm, eps)
    for name, o in (("悪い側", waru), ("良い側", yoi)):
        say(f"(B) {name}：" + "  ".join(f"{k} = {o[k]!r}" for k in ("E0", "E1", "E2", "v0", "v1", "K0")) + f"  左 = {o['hidari']!r}  右 = {o['migi']!r}  成る = {o['naru']}")
    if s.real >= -10*ds: b = SOTO + "（Re s）"
    elif waru["naru"]: b = NAIBU
    elif not yoi["naru"]: b = SOTO
    else: b = "言えない（余裕が丸めより小さい）"
    return w, b


# ---- 2 節：本物の呼び出し ----
def choku(m):
    """固有の方程式の残りを 250 点で直に見る。戻り：rho_直、行ごとの値、eta′（L の側と H の側）"""
    t = 2*np.pi*np.arange(NZ)/NZ; z = m.R*np.exp(1j*t); co, si = np.cos(t), np.sin(t)
    C = np.array([np.cos(k*t) for k in MS])*2/NZ; S = np.array([np.sin(k*t) for k in MS])*2/NZ; comp = lambda f: np.r_[C @ f, S @ f]
    q = {}
    for ph in "LH":
        p, u, v, ux, uy, vx, vy = m.field(ph, z); mu = m.mu[ph]; ur, ut = u*co + v*si, v*co - u*si; a, b, c = 2*mu*ux, mu*(uy + vx), 2*mu*vy
        rr = a*co*co + 2*b*co*si + c*si*si; rt = (c - a)*co*si + b*(co*co - si*si); q[ph] = ur, ut, rt, m.rho[ph]*m.s*p + rr
    n2 = M**2 - 1.; gam = (n2*m.g/m.R**2*(C @ q["H"][0])/m.s) @ np.array([np.cos(k*t) for k in MS])      # system() と同じく H の側の u_r
    rows = [(q["H"][i], q["L"][i]) for i in range(3)] + [(q["H"][3], q["L"][3], gam)]; each = []
    for terms in rows:
        res = terms[0] - terms[1] - (terms[2] if len(terms) == 3 else 0)
        each.append(float(np.abs(comp(res)).max()/max(np.abs(comp(f)).max() for f in terms)))
    etas = []
    for ph in "LH": a = (C @ q[ph][0])/m.s; etas.append(a/a[I3])
    return float(np.max(each)), each, etas


def kumi(name, call, start, eps):
    """call(sv, MS) が固有の形を作る"""
    say(); say(f"==== {name}（eps = {eps!r}） ====")
    m = call(start, MS); s = complex(m.s); eta = np.array(m.eta)
    rho, each, etas = choku(m)
    say("rho_直 の行ごと（法線の速度・接線の速度・接線の応力・法線の応力） = " + ", ".join(repr(x) for x in each))
    d = [np.abs(e - eta) for e in etas]
    for ph, x in zip("LH", d): say(f"max|eta′({ph}) - eta| = {float(x.max())!r}")
    ss = []
    for f in FACT:
        m2 = call(start*f, MS); ss.append(complex(m2.s)); d.append(np.abs(np.array(m2.eta) - eta))
        say(f"始め × {f!r}：s″ = {complex(m2.s)!r}   max|eta″ - eta| = {float(d[-1].max())!r}   residual = {float(m2.residual)!r}")
    delta = np.max(np.array(d), axis=0); ds = float(np.max([abs(x - s) for x in ss]))      # np.max は NaN を残す
    w, b = judge(s, start, eta, delta, ds, rho, float(m.residual), m.sing, eps)
    # 照らし 3（記録だけ。語に使わない）
    try:
        MS31 = tuple(range(1, 32, 2)); m3 = call(start, MS31); M3 = np.array(MS31, float); keep = M3 != 3
        say("照らし 3（MS = 1〜31。語に使わない）D0, D1, D2 = " + ", ".join(repr(float((M3**j*np.abs(m3.eta))[keep].sum())) for j in (0, 1, 2)) + f"   s = {complex(m3.s)!r}   residual = {float(m3.residual)!r}")
    except Exception as e:
        say(f"照らし 3（語に使わない）：出せない（{type(e).__name__}: {e}）")
    say(f"語：{name} W = {w}"); say(f"語：{name} B = {b}")
    return name, w, b


def hon(dai):
    dai = os.path.abspath(dai); step = os.path.normpath(os.path.join(dai, "../../../crest/step")); sys.path[:0] = [dai, step]
    import start145 as S1, nami_omoi980 as NO
    assert os.path.dirname(os.path.abspath(S1.__file__)) == dai and os.path.dirname(os.path.abspath(NO.__file__)) == dai
    val = lambda j, *k: (val(j[k[0]], *k[1:]) if k else j["v"])
    with open(os.path.join(dai, "kotei980.json")) as f: A = json.load(f)
    with open(os.path.join(dai, "kotei_wb980.json")) as f: B = json.load(f)
    r, T = val(A, "W", "R"), val(A, "W", "T"); U = val(B, "B", "U"); epsl, epsh = val(A, "W", "eps"), val(B, "W", "epsh")
    lo, mul, gl = (val(A, "W", "l", k) for k in ("rho_omoi", "mu", "gamma")); ho, muh, gh = (val(B, "W", "h", k) for k in ("rho_omoi", "mu", "gamma"))
    light = dict(rL=lo/1000, rH=lo, mL=mul, mH=mul, g=gl, Rr=r); heavy = dict(rL=ho, rH=ho/1000, mL=muh, mH=muh, g=gh, Rr=r)
    # 紙の固定の数と照らす
    assert light == dict(rL=1e-3, rH=1, mL=.01, mH=.01, g=.1, Rr=.26) and heavy == dict(rL=1, rH=1e-3, mL=.01, mH=.01, g=.1, Rr=.26), (light, heavy)
    assert (r, T, epsl, epsh, list(U)) == (R, .375, .02, .025, [1.2, .6]) and abs(math.hypot(*U) - UU) < 1e-15 and S1.TH0 == TH0 and NO.S0 == -1.8 + 11.6j
    say(f"980_dai = {dai}"); say(f"R = {r!r}  |U| = {UU!r}  Theta0 = {S1.TH0!r}  T = {T!r}  軽い滴 {light}  重い滴 {heavy}")
    return [kumi("軽い滴", lambda sv, ms: S1.Mode(MS=ms, sv=sv, **light), complex(S1.S_BOX), epsl),
            kumi("重い滴", lambda sv, ms: NO.ModeO(MS=ms, sv=sv, **heavy), complex(NO.S0), epsh)]


# ---- --kami：手書きの入力で 4 節の行を 1 つずつ ----
def kami():
    eps = .02; W_IM = "言えない（Im s）"; W_CHIISAI = "言えない（外とは書かない。点の上の小ささだけで、同時に 0 とは分けられない）"; B_RE = SOTO + "（Re s）"; B_YOYU = "言えない（余裕が丸めより小さい）"
    tool = lambda n: "言えない（道具。" + n + "）"
    def eta(**kw):
        e = np.zeros(len(MS), complex); e[I3] = 1
        for k, v in kw.items(): e[MS.index(int(k[1:]))] = v
        return e
    base = dict(s=-1 + 10j, start=None, eta=eta(), delta=np.zeros(len(MS)), ds=1e-12, rho=1e-12, residual=1e-12, sing=(1., 1e-12))
    # (B) の左 = 右 になる |s| を二分法で（eta_3 だけ）。悪い側と良い側が、その両側に分かれる
    lo, hi = 10., 80.
    for _ in range(200):
        mid = (lo + hi)/2
        if b_side([0, 0, 0], mid, eps)["naru"]: lo = mid
        else: hi = mid
    x = (lo + hi)/2
    cases = [("W1 で内・B 内", {}, NAIBU, NAIBU),
             ("道具 residual", dict(residual=1e-9), tool("residual"), tool("residual")),
             ("道具 rho_直", dict(rho=1e-7), tool("rho_直"), tool("rho_直")),
             ("道具 delta_s", dict(ds=1e-6), tool("delta_s"), tool("delta_s")),
             ("道具 Delta_2", dict(delta=np.full(len(MS), 1e-9)), tool("Delta_2"), tool("Delta_2")),
             ("道具 sing", dict(sing=(1., 1e-5)), tool("sing[1]/sing[0]"), tool("sing[1]/sing[0]")),
             ("道具 根が離れる", dict(start=1.5*(-1 + 10j)), tool("根が始めから離れ過ぎ"), tool("根が始めから離れ過ぎ")),
             ("W の Im s", dict(s=-1 + 0j), W_IM, NAIBU),
             ("B の Re s", dict(s=1 + 10j), NAIBU, B_RE),
             ("W2 で内", dict(eta=eta(m1=2j)), NAIBU, NAIBU),
             ("W2 で言えない（θ = 0 で G = G′ = 0）・B の外（良い側）", dict(eta=eta(m1=-2, m5=1)), W_CHIISAI, SOTO),
             ("B の外（2E0 >= 1）", dict(eta=eta(m5=30)), NAIBU, SOTO),
             ("B の余裕が丸めより小さい", dict(s=x*(-.6 + .8j), ds=1e-9*x), NAIBU, B_YOYU)]
    ng = 0
    for name, change, ww, bw in cases:
        a = dict(base, **change); a["start"] = a["s"] if a["start"] is None else a["start"]
        say(); say(f"==== 手書き：{name} ====")
        w, b = judge(eps=eps, **a); ok = (w, b) == (ww, bw); ng += not ok
        say(f"語：W = {w}"); say(f"語：B = {b}"); say(f"期待：W = {ww}   B = {bw}   {'合' if ok else '否'}")
    say(); say(f"--kami：{len(cases)} 件、否 {ng} 件")
    return ng


def main(a):
    if len(a) != 2: print(__doc__, file=sys.stderr); return 2
    src, out = a
    if os.path.exists(out) or not os.path.isdir(os.path.dirname(os.path.abspath(out))): print(f"出力が在るか、置き場が無い。上書きしない：{out}", file=sys.stderr); return 2
    if src == "--kami": say("#1333 の台本の手書きの確かめ（本物の関数は呼ばない）"); rc = 1 if kami() else 0
    else:
        say("#1333 の固有の係数と読みの表（保証つきではない：倍精度の値と、その差の大きさで見る余裕だけ）")
        words = hon(src); rc = 0
        say(); say("==== 4 つの語 ====")
        for name, w, b in words: say(f"{name} W = {w}"); say(f"{name} B = {b}")
    text = "\n".join(OUT) + "\n"
    with open(out, "x", encoding="utf-8") as f: f.write(text)
    sys.stdout.write(text); return rc


if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
