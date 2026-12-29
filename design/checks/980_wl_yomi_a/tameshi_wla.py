"""作った入力だけの試し（本物の走りの記録は開かない）：python tameshi_wla.py KI OUT。KI：流す版 Y（f14db4ff）の木（crest/step の 4 つと 980_dai の 2 つで足りる）。git の中で流す（Y の中身を引く）。OUT：空の場所（終わったら消してよい）。
走りの記録の形は run980.py（1ac5b366）の字から起こした。曲線は、a(t_j) が決めた数になるように振幅を合わせて作る。"""
import sys, os, io, json, math, shutil, hashlib, contextlib; import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import yomu_wla as Y
KI, OUT = sys.argv[1:3]; assert not os.path.exists(OUT) or not os.listdir(OUT); os.makedirs(OUT, exist_ok=True); Y.kariru(KI); from t4 import pphi
KZ, BAD = [0], []
def row(what, ok, show=""): KZ[0] += 1; BAD.append(what) if not ok else None; print(f"{'ok ' if ok else 'BAD'} {KZ[0]:3d} {what}  {show}", flush=True)
def tomaru(f):
    try: f(); return None
    except SystemExit as e: return str(e.code)
t = np.arange(16)/40; AA = np.array([Y.a_kotae(x) for x in t]); SK = Y.atehame(AA[1:], t[1:])
# ---------- 作る側（読む台本の積分を使わない所は、名に「別」と書く） ----------
NODE = {}
def naisou(z):
    n = len(z); NODE.setdefault(n, np.linalg.inv(np.stack([pphi(np.arange(n)*1. - m, n) for m in range(n)], 1))); return NODE[n] @ z
def kei(n, z0, al):
    """rho^2 = R^2 + 2 R eps R al cos 3(th - TH0) を、角度の等間隔の節点で通る曲線（滴の中心 z0）"""
    nc = 2*n//3; th = 2*np.pi*np.arange(nc)/nc; return naisou(z0 + np.sqrt(Y.R**2*(1 + 2*Y.EPS*al*np.cos(3*(th - Y.TH0))))*np.exp(1j*th))
def awaseru(n, z0, a):
    """a(t) の値が a になる曲線（割線法）"""
    f = lambda x: Y.a_kyokusen(kei(n, z0, x), z0) - a; x, y = a, a + 1e-3; fx, fy = f(x), f(y)
    for _ in range(20):
        if fx == fy or abs(fy) < 1e-15: break
        x, fx, y = y, fy, y - fy*(y - x)/(fy - fx); fy = f(y)
    return kei(n, z0, y)
RMS = lambda x: math.sqrt(np.mean(np.asarray(x)**2)); U1 = np.r_[0., np.cos(11*t[1:] + .4)]; U1 /= RMS(U1[1:])
def nami(s, C=None):
    """当てはめの答えが s ちょうどになる a(t)"""
    if C is None: A = np.c_[np.exp(SK*t[1:]).real, -np.exp(SK*t[1:]).imag]; x = np.linalg.lstsq(A, AA[1:], rcond=None)[0]; C = complex(*x)
    return (C*np.exp(s*t)).real
def e_kiroku(name, F, s0=1e-13):
    """e_n の和の分が F（F_a の単位、S0 の分を引いた後）になる dual_s"""
    n, p, M = Y.toku(name); return max(F*Y.WARU - 10*s0, 0.)/M/2
def tsukuru(root, name, a, ds=1e-16, kowasu=None, c_kowasu=None):
    n, p, M = Y.toku(name); tau = Y.T/M; nc = 2*n//3; z0 = Y.chuushin(n, p); d = f"{root}/{name}"; os.makedirs(d); CC = [awaseru(n, z0, x) for x in a]; c = lambda k: CC[min(round(15*k/M), 15)]; INF = math.inf
    head = dict(Y.yoyaku_atama(name), ten=256, hyou=Y.HYOU_SHA, notes={}, start_sha256=hashlib.sha256(CC[0].tobytes()).hexdigest(), sha256=dict(Y.Y_MEI)); LI = Y.teishi(n, tau)
    kn = lambda: dict(work_s=1e-20, work_e=1e-20, dual_s=ds, dual_e=0., before=.5, after=.5, L0=1.6, L1=1.6, drop=1e-9, dA=0., mu=1., sg=.1); m = lambda k: dict(e_L=INF, e_H=INF, mass_L=.2, mass_H=.8, e_G=1e-6, E=.5, mom=[0., 0.], area=math.pi*Y.R**2*(1 + 1e-13*(k % 3)), sat=1e-16, u_rho=.1, umax_L=.2, umax_H=.2, kin_U=.5, surf_U=1e-9, dumax_L=.2, dumax_H=.2, n_own=100, dG=1e-6, dw_L=1e-4, dw_H=1e-4)      # 流れ 0 の相の比の欄 e_L・e_H・st_*・st11_* は Infinity が「無傷」（8173613033）
    L = [dict(head=head), dict(lines=LI, CQ=.01), dict(rec=dict(k=0, **m(0)))] + [dict(rec=dict(k=k, cells=[0, 0], stop=dict(curve=LI["curve"]*.1, curve_it=[1e-9, 1e-15], solve=LI["solve"]*.5, theta=0., theta_it=[[1e-9, 1e-17]], map=0.), **m(k), kn=kn(), st_L=INF, st_H=INF, st11_L=INF, st11_H=INF, st_K=.5, st_G=1e-6, dsurf=1e-6, work=1e-6, bad_w=0., theta=dict(L=[1, 1e-15], H=[1, 1e-15]), curve=[[.1], [.1]], E_step=dict(before=.5, after=.5, visc=1e-9))) for k in range(1, M + 1)] + [dict(done=True, secs=1., cpu=1., peak_GB=1., E_next=[.5, .5])]
    L = kowasu(L) if kowasu else L; open(d + "/log", "w").write("".join(x if isinstance(x, str) else json.dumps(x) + "\n" for x in L))
    for k in range(M + 1):
        x = dict(c1=c(k), y1=np.zeros(3), cells=np.zeros(2, int)); x = c_kowasu(k, x) if c_kowasu else x
        if x is not None: np.savez(f"{d}/s_{k:03d}.npz", **x)
    return Y.hashiri(root, name)
def yoso(d=(4e-4, 1e-4, 2.5e-5), s=None, F=1e-7):
    """位置 1 つの、60〜480 歩の a と dual_s。Delta が d ちょうど、480 歩の当てはめが s ちょうど"""
    b = nami(SK if s is None else s); a = {480: b, 240: b + d[2]*U1}; a[120] = a[240] + d[1]*U1; a[60] = a[120] + d[0]*U1; return a, F
KAI = [0]
def basho(): KAI[0] += 1; r = f"{OUT}/k{KAI[0]}"; os.makedirs(r); return r
MOTO = basho(); Q0 = {}
for m in Y.DAN[1]: Q0[m] = tsukuru(MOTO, m, AA + 1e-4*U1)
A0, F0 = yoso()
for m in Y.DAN[2]: Q0[m] = tsukuru(MOTO, m, A0[Y.toku(m)[2]], e_kiroku(m, F0))
S0 = ("S0_l_48_1", 1e-13)
def kae(kw=None, dan=2, s0=S0, **q): return Y.hantei({**Q0, **(kw or {}), **q}, dan, s0)
def ichi(p, **k):
    """位置 p の 4 本を作り直す"""
    a, F = yoso(**k); r = basho(); return {Y.namae(p, M): tsukuru(r, Y.namae(p, M), a[M], e_kiroku(Y.namae(p, M), F)) for M in Y.HOSOI}
def ippon(name, a=None, **k): n, p, M = Y.toku(name); return {name: tsukuru(basho(), name, (AA + 1e-4*U1 if n < 48 else A0[M]) if a is None else a, e_kiroku(name, F0) if n == 48 else 1e-16, **k)}
FD = lambda q: (q["fuda"], q["ban"])
# ---------- 1 量 ----------
print("## 量（別の解と照らす）")
r = np.random.default_rng(1)
for n, p in ((24, "1"), (36, "1"), (48, "2"), (48, "3")):      # 別：角度の一様な標本を、曲線の値から角度を逆に解いて取る（台形則）
    z0 = Y.chuushin(n, p); c = kei(n, z0, .6) + 1e-3*Y.R*r.standard_normal(2*n//3); th = 2*np.pi*(np.arange(40000) + .5)/40000; nc = 2*n//3; s = (th*nc/(2*np.pi)) % nc
    for _ in range(30): z = Y.EVALZ(c, s) - z0; dz = Y.EVALZ(c, s, 1); s = s - np.angle(z*np.exp(-1j*th))/((np.conj(z)*dz).imag/np.abs(z)**2)
    b = np.mean(np.abs(Y.EVALZ(c, s) - z0)*np.cos(3*(th - Y.TH0)))*2/(Y.R*Y.EPS); d = abs(b - Y.a_kyokusen(c, z0)); row(f"a(t)：格子 {n}・位置 {p} のゆがめた曲線を、角度の標本（別）で", d < 1e-9, f"差 {d:.0e}")
d = max(abs(Y.a_kyokusen(kei(24, 0j, x), 0j) - x) for x in (.7, -.4)); row("a(t)：3 つ山の曲線で、振幅そのもの（eps^2 と補間の桁の差）", 1e-9 < d < 2e-2, f"{d:.0e}")
lin = np.exp(-1j*math.pi/4 + (-3.51323226 + 9.73412177j)*t).real; d = np.abs(AA - lin).max(); row("a_答：線形の Re e^{-i pi/4 + st} と、eps^2 の桁だけ違う", 1e-7 < d < 1e-3, f"{d:.1e}"); d = max(abs(Y.a_kotae(x) - Y.NAMI.answer(x)) for x in t); row("a_答：nami980.answer と同じ", d < 1e-14, f"{d:.0e}")
from scipy.optimize import least_squares
for i, s in enumerate((-3.4 + 9.8j, -3.0 + 10.4j, -4.5 + 9.0j)):
    y = ((.8 - .5j)*np.exp(s*t[1:])).real; d = abs(Y.atehame(y, t[1:]) - s); row(f"当てはめ：作った a(t) の s = {s} を返す", d < 1e-10, f"{d:.0e}")
    y = y + 1e-3*r.standard_normal(15); g = Y.atehame(y, t[1:]); f = lambda q: ((q[0] + 1j*q[1])*np.exp((q[2] + 1j*q[3])*t[1:])).real - y; b = least_squares(f, [.8, -.5, s.real, s.imag], xtol=1e-15, ftol=1e-15, gtol=1e-15).x; d = abs(g - complex(b[2], b[3])); row("  でたらめを足した a(t) で、別の最小二乗（scipy、信頼域）と同じ", d < 1e-6, f"{d:.0e}")
row("当てはめ：a_答 の s は、固有の値の近く", abs(SK - (-3.51323226 + 9.73412177j)) < 5e-3, f"{SK:.6f}"); row("当てはめ：有限でない数は、収束しない", Y.atehame(np.r_[AA[1:15], np.nan], t[1:]) is None)
hazu = np.array([(-1)**j for j in range(16)], float); row("当てはめ：1 点ごとに符号が替わる a は、収束しない", Y.atehame(hazu[1:], t[1:]) is None)
q = dict(kn=dict(dual_s=2e-12, dual_e=3e-12), E_step=dict(visc=4e-6), stop=dict(theta=5e-14, map=6e-16)); w = 2*2e-12 + 3e-12 + math.sqrt(1.*4e-6/(.001*.01))*(5e-14 + 6e-16); row("e_n：手の式と同じ", abs(Y.nokori(q, .001)/w - 1) < 1e-14)
row("F_a の割る数は .80836 eps（表の .01617）", abs(Y.WARU/Y.EPS - .80836) < 1e-5 and abs(Y.WARU - .01617) < 1e-5, f"{Y.WARU:.6f}"); row("床：S0 の分を渡した時だけ値が出て、渡さないと止まる（補いの 2 節の②）", abs(Y.yuka(1e-12, 1e-13) - 2e-12/Y.WARU) < 1e-20 and "S0" in (tomaru(lambda: Y.yuka(1e-12, None)) or ""))
row("Delta：作った差のとおり", all(abs(x/y - 1) < 1e-8 for x, y in zip(kae()["yuka"]["1"]["Delta"], (4e-4, 1e-4, 2.5e-5))))
# ---------- 2 線 ----------
print("## 線と語")
o = kae(); row("全部が線の内：14 本は「線の内」、(イ)・G4 は判定不能のまま", (o["kumi"], o["i"], o["G4"]) == ("線の内", "判定不能", "判定不能") and not o["FAIL"] + o["INVALID"] + o["NOT_RUN"] + o["yomenai"] + o["chui"], str(o["yomenai"] + o["INVALID"])[:200]); row("  線 10t の 6 つが合格、線 11 の 3 つが内", [g["go"] for g in o["tani"].values()] == ["合格"]*6 and [o["hashiri"][m]["sen11"] for m in Y.FUTO5[2:]] == ["内"]*3)
row("時間の比 3.5 は合格、3.2 は未達（表の 5.3 節）", [Y.ryoutan(x*1e-5, 1e-5, 0.)[0] for x in (3.5, 3.2)] == ["合格", "未達"]); o = kae(ichi("2", d=(3.5*3.2*2.5e-5, 3.2*2.5e-5, 2.5e-5), F=1e-10)); row("  走りから：Delta1/Delta2 = 3.5 は合格、Delta2/Delta3 = 3.2 は未達", [o["tani"][k]["go"] for k in ("2:1", "2:2")] == ["合格", "未達"] and o["kumi"] == o["i"] == o["G4"] == "未達")
row("線のすぐ内と外：3.3 ちょうどは合格、3.3(1 - 1e-12) は未達（床 0）", [Y.ryoutan(x, 1., 0.)[0] for x in (3.3, 3.3*(1 - 1e-12))] == ["合格", "未達"])
F = .1; ed = lambda A: Y.ryoutan(A, 1., F)[0]; row("両端：合格 → 間 → 未達（床 .1、境 4.16 と 2.44）", [ed(3.3*1.2 + .2 + 1e-9), ed(3.3*1.2 + .2 - 1e-9), ed(3.3*.8 - .2), ed(3.3*.8 - .2 - 1e-9)] == ["合格", "間", "間", "未達"])
row("割れない：Delta3 <= 2F は「間」（表の 5.3 節）。ちょうど 0 も、両方 0 も", [Y.ryoutan(*x)[0] for x in ((1., .1, .1), (1., .2, .1), (1., 0., 0.))] == ["間"]*3); w = Y.ryoutan(20., 1.9, 1.); row("補いの 1 節の例（F = 1、20、1.9）は「間」、合格の端は約 4.6", w[0] == "間" and abs(w[1] - 18/3.9) < 1e-12 and w[2] is None)
o = kae(ichi("3", d=(4e-4, 1e-4, 2.5e-5), F=6e-6)); row("比の 1 つが合格でなく「間」：判定不能", o["tani"]["3:2"]["go"] == "間" and o["kumi"] == "判定不能" and not o["FAIL"], str([(g["go"], round(g["shita"], 2), round(g["ue"], 2)) for g in o["tani"].values() if g["ichi"] == "3"]))
o = kae(ichi("3", d=(2e-4, 1e-4, 1e-5), F=6e-6)); row("比の 1 つが間で、1 つが未達：組は未達（隠さない）", [o["tani"][k]["go"] for k in ("3:1", "3:2")] == ["未達", "間"] and o["kumi"] == "未達")
x = ichi("1"); w = Y.namae("1", 60); x.update({w: tsukuru(basho(), w, A0[60], e_kiroku(w, 6e-6))}); o = kae(x); row("床は、同じ位置の 4 つの F_a の一番大きい物を、2 つの比の両方に使う", all(abs(o["tani"][k]["F"]/6e-6 - 1) < 1e-9 for k in ("1:1", "1:2")) and abs(o["tani"]["2:1"]["F"]/1e-7 - 1) < 1e-9 and o["tani"]["1:2"]["go"] == "間")
def s_(om, ga): return complex(SK.real*(1 + ga), SK.imag*(1 + om))
for om, ga, w in ((.00034, 0, "内"), (.00036, 0, "FAIL"), (-.00034, 0, "内"), (-.00036, 0, "FAIL"), (0, .0069, "内"), (0, .0071, "FAIL"), (0, -.0071, "FAIL"), (.001, 0, "FAIL")):
    q = ippon("W_l_48_1", nami(s_(om, ga))); g = kae(q); h = g["hashiri"]["W_l_48_1"]; row(f"線 11：角振動数 {100*om:+.3f} %・減衰率 {100*ga:+.2f} % は{w}", h["sen11"] == w and abs(h["omega"] - abs(om)) < 1e-9 and abs(h["gensui"] - abs(ga)) < 1e-8 and (w == "内" or g["kumi"] == "未達"))
q = ippon("W_l_48_2", nami(s_(.001, 0))); g = kae(q); row("線 11 は位置 2・3 にも当たる", [x for x in g["FAIL"] if x.startswith("線 11")] == [x for x in g["FAIL"] if "線 11 の外：W_l_48_2（W2）" in x] != []); q = ippon("W_l_36_1", nami(s_(.01, 0))); g = kae(q); row("格子 36 の外れは線 11 に当てない（並べるだけ）", g["kumi"] == "線の内" and abs(g["hashiri"]["W_l_36_1"]["omega"] - .01) < 1e-9)
q = ippon("W_l_48_1_60", np.r_[A0[60][0], np.abs(AA[1:]) + .01]); g = kae(q); row("符号が 1 度も替わらない a：試しにならない → 判定不能", FD(q["W_l_48_1_60"]) == ("読める", None) and any("符号" in x for x in g["yomenai"]))
def ni(p, a0): return {k: v for M in Y.HOSOI for k, v in ippon(Y.namae(p, M), np.r_[a0, A0[M][1:]]).items()}      # 位置 p の 4 本の、始めの値だけを同じに替える
for b, w in ((.9e-3, False), (1.1e-3, True)): g = kae(ni("3", AA[0] + b)); row(f"a(0) の外れ {b:.1e} は、{'行 2（判定不能）' if w else '当たらない'}", bool(g["hashiri"]["W_l_48_3_120"]["gyou2"]) is w and g["kumi"] == ("判定不能" if w else "線の内"))
q = ippon("W_l_24_1", hazu*.9 + np.r_[AA[0] - .9, np.zeros(15)]); g = kae(q); row("格子 24 の当てはめが収束しない：「読めない」→ 判定不能（FAIL ではない）", g["hashiri"]["W_l_24_1"]["atehame"] == "収束しない" and g["kumi"] == "判定不能" and not g["FAIL"]); q = ippon("W_l_48_1", hazu*.9 + np.r_[A0[480][0] - .9, np.zeros(15)]); g = kae(q); row("  格子 48 なら、線 11 は「読めない」で、線 10t は別に読む", g["hashiri"]["W_l_48_1"]["sen11"] == "読めない" and g["tani"]["1:2"]["go"] == "未達")
z = Q0["W_l_48_2"]["ryou"]["a"]; keep = Y.chuushin; Y.chuushin = lambda n, p: keep(n, "1"); w = Y.hashiri(MOTO, "W_l_48_2")["ryou"]["a"]; Y.chuushin = keep; d = max(abs(a - b) for a, b in zip(z, w)); row("位置 2 の走りを位置 1 の中心で読むと合わない（2 本の合う幅 1e-10 より、ずっと大きい）", d > 1e-5 and max(abs(a - b) for a, b in zip(z, A0[480])) < 1e-13, f"差 {d:.1e}")
o = Y.hantei({m: Q0[m] for m in Y.DAN[1]}, 1); row("段 1：2 本だけで読め、床と線 10t・11 を出さない。(イ) は判定不能", o["kumi"].startswith("（段 1") and not o["tani"] and o["i"] == "判定不能" and "sen11" not in o["hashiri"]["W_l_36_1"])
# ---------- 3 記録 ----------
print("## 記録の外れ")
def rec(L, k): return next(x["rec"] for x in L if isinstance(x, dict) and x.get("rec", {}).get("k") == k)
def niru(f):
    def g(L): return f(L) or L
    return g
def tate(what, f, fuda, ban, word=None, name="W_l_48_1_60", c=None, more=None):
    q = ippon(name, kowasu=niru(f) if f else None, c_kowasu=c); g = kae(q); x = FD(q[name]); row(what, x == (fuda, ban) and (word is None or g["kumi"] == word) and (more is None or more(q[name], g)), f"{x} {'／'.join(q[name]['wake'])[:150]}"); return g
def owari(k, why): return lambda L: L[:3 + k] + [dict(died=k, why=why)]
def wo(p, v, k=7):
    def f(L):
        q = rec(L, k)
        for x in p[:-1]: q = q[x]
        if v is None: q.pop(p[-1])
        else: q[p[-1]] = v
    return f
def ryouhou(*f):
    def g(L):
        for x in f: L = x(L) or L
        return L
    return g
hd = lambda **k: lambda L: L[0]["head"].update(k); nashi = lambda *k: lambda L: [L[0]["head"].pop(x) for x in k] and None; tochuu = lambda L: L[:40]; NAN = math.nan
row("素の走り：正しい記録の Infinity（e_L・st_L ほか 6 欄。相手の流れが 0）は外れにしない", FD(Q0["W_l_48_1"]) == ("読める", None) and Q0["W_l_48_1"]["hajime_inf"] == 2*481 + 4*480 and not Q0["W_l_48_1"]["chui"])
g = tate("60 歩だけ died：INVALID、1:1 は INVALID、1:2 は読む、組は判定不能", owari(9, "RuntimeError: stop line not reached: theta"), "INVALID", 2, "判定不能", c=lambda k, x: x if k < 9 else None, more=lambda q, g: g["tani"]["1:1"]["go"] == "INVALID" and g["tani"]["1:2"]["go"] == "合格" and "この組で止まった" in q["wake"][0] and not g["FAIL"])
g = kae({**ippon("W_l_48_1_60", kowasu=owari(9, "x"), c_kowasu=lambda k, x: x if k < 9 else None), **ippon("W_l_48_2", nami(s_(.001, 0)))}); row("FAIL と INVALID が両方：組・(イ)・G4 は未達、項目 16 は動かさない", (g["kumi"], g["i"], g["G4"]) == ("未達",)*3 and "判定不能" in g["koumoku16"])
tate("died の後に切れた行が在っても、died", lambda L: L[:20] + [dict(died=17, why="x"), '{"rec": {"k": 1'], "INVALID", 2); tate("壊れた行の中の died も、died", lambda L: L[:20] + ['{"died": 17, "why": "Run'], "INVALID", 2)
tate("頭の ten が違う：INVALID が先（died が在っても）", ryouhou(hd(ten=64), owari(9, "x")), "INVALID", 1, more=lambda q, g: any("ten" in x for x in g["chui"]) and any("止まった" in x for x in q["wake"])); tate("頭の hyou が前の表（64 点）", hd(hyou="1006703c64488ebdf8b1c93542719689b80ee93a138830c292e1770425ac0745"), "INVALID", 1); tate("頭の hyou が無い", nashi("hyou"), "INVALID", 1)
tate("線に使う欄（dual_s）の NaN：done が在っても INVALID", wo(("kn", "dual_s"), NAN), "INVALID", 3, "判定不能"); tate("  done も died も無くても INVALID（NOT RUN にしない）", ryouhou(wo(("stop", "theta"), NAN), tochuu), "INVALID", 3); tate("  Infinity（visc）も", wo(("E_step", "visc"), math.inf), "INVALID", 3); tate("  stop.curve の NaN も", wo(("stop", "curve"), NAN), "INVALID", 3)
tate("  壊れた行の中で、欄の名が読める NaN も INVALID", lambda L: L[:30] + ['{"rec": {"k": 28, "stop": {"curve": 1e-15, "theta": NaN, "ma'], "INVALID", 3); tate("  壊れた行で、欄の名が読めない NaN は NOT RUN（字を並べる）", lambda L: L[:30] + ['NaN, 1.0], "x": 3'], "NOT RUN", 6, more=lambda q, g: len(q["kowareta_gyou"]) == 1); tate("  壊れた行の theta で、stop の中か決まらない物も NOT RUN", lambda L: L[:30] + ['"theta": NaN, "q'], "NOT RUN", 6); tate("  歩の欄の theta（重ね直しの列）の NaN は、stop.theta と混ぜない", wo(("theta",), dict(L=[1, NAN])), "読める", None, "線の内", more=lambda q, g: len(q["chui"]) == 1)
tate("表の記録の欄（area）の NaN：done が在れば INVALID", wo(("area",), NAN), "INVALID", 7); tate("  done が無くても area の NaN は INVALID（丑）", ryouhou(wo(("area",), NAN), tochuu), "INVALID", 2); tate("表が名指さない欄（sat）の NaN：札は替えず、並べる", wo(("sat",), NAN), "読める", None, "線の内", more=lambda q, g: "sat" in q["chui"][0])
tate("曲線 c1 の NaN：INVALID", None, "INVALID", 3, c=lambda k, x: {**x, "c1": x["c1"]*NAN} if k == 8 else x); tate("欄が欠ける（dual_e）：INVALID、残りの比は読む", wo(("kn", "dual_e"), None), "INVALID", 7, "判定不能", more=lambda q, g: g["tani"]["1:2"]["go"] == "合格"); tate("  数でない字も欠け", wo(("kn", "dual_e"), "nan"), "INVALID", 7)
tate("歩が 1 つ欠ける", lambda L: L[:20] + L[21:], "INVALID", 7); tate("同じ歩が 2 度", lambda L: L[:21] + L[20:], "INVALID", 7); tate("61 歩目が在る", lambda L: L[:-1] + [dict(rec=dict(rec(L, 60), k=61)), L[-1]], "INVALID", 7); tate("頭が 2 つ", lambda L: L[:1] + L, "INVALID", 7); tate("状態のファイルが 1 つ無い", None, "INVALID", 7, c=lambda k, x: x if k != 8 else None, more=lambda q, g: g["tani"]["1:1"]["ryoutan"] is None); tate("状態の c1 の形が違う", None, "INVALID", 7, c=lambda k, x: {**x, "c1": x["c1"][:-1]} if k == 8 else x)
tate("resumed・paused の行は、余りに数えない", lambda L: L[:30] + [dict(paused=27, secs=1.), dict(resumed=27)] + L[30:], "読める", None, "線の内"); tate("paused で終わる：NOT RUN", lambda L: L[:30] + [dict(paused=27, secs=1.)], "NOT RUN", 6, "判定不能", more=lambda q, g: "paused" in q["wake"][0] and g["tani"]["1:1"]["go"] == "NOT RUN"); tate("行の途中で切れる：NOT RUN", lambda L: L[:30] + ['{"rec": {"k": 28, "ce'], "NOT RUN", 6); tate("空の記録：NOT RUN", lambda L: [""], "NOT RUN", 6, c=lambda k, x: None); q = Y.hashiri(basho(), "W_l_48_1_60"); row("置き場が無い：NOT RUN", FD(q) == ("NOT RUN", 6)); tate("done が在り、間の行が壊れている：INVALID", lambda L: L[:30] + ['{"rec": {"k": 28, "ce\n'] + L[31:], "INVALID", 7)
tate("cells が 0 でない歩：INVALID", wo(("cells",), [1, 0]), "INVALID", 4); tate("  状態の cells も", None, "INVALID", 4, c=lambda k, x: {**x, "cells": np.array([0, 1])} if k == 5 else x); tate("頭の設定（粘性）が違う：INVALID で P 統括へ", hd(muL=.02), "INVALID", 5, more=lambda q, g: any("頭の設定" in x for x in g["chui"])); tate("  done が無くても", ryouhou(hd(theta=.1), tochuu), "INVALID", 5); tate("  died が在れば、止まった事が先", ryouhou(hd(CQ=.1), owari(9, "x")), "INVALID", 2); tate("頭の欄が無いだけ（kn）：欠け", nashi("kn"), "INVALID", 7); tate("  足し無しの走り（kn = false）は設定の違い", hd(kn=False), "INVALID", 5)
tate("停止の線を超えた歩が在るのに done", wo(("stop", "solve"), 1e-3), "INVALID", 7); tate("lines の式の違い", lambda L: L[1]["lines"].update(theta=1.), "INVALID", 7)
q = ippon("W_l_48_1", nami(s_(.001, 0)), kowasu=niru(wo(("cells",), [1, 0]))); g = kae(q); row("INVALID の走りの、線の外の量：FAIL にせず、必ず並べる", g["hashiri"]["W_l_48_1"]["sen11"] == "INVALID" and not g["FAIL"] and any("線 11 の外" in x for x in g["chui"]) and g["kumi"] == "判定不能")
x = ichi("1", d=(2e-4, 1e-4, 2.5e-5)); w = Y.namae("1", 60); x.update({w: tsukuru(basho(), w, yoso(d=(2e-4, 1e-4, 2.5e-5))[0][60], e_kiroku(w, F0), kowasu=niru(wo(("cells",), [1, 0])))}); g = kae(x); row("INVALID の単位の、線 10t の外：同じ", g["tani"]["1:1"]["go"] == "INVALID" and g["tani"]["1:1"]["ryoutan"] == "未達" and any("線 10t の外" in x for x in g["chui"]) and not g["FAIL"])
w = Y.namae("1", 60); q = {w: tsukuru(basho(), w, A0[60], e_kiroku(w, 6e-6), kowasu=niru(wo(("cells",), [1, 0])))}; g = kae(q); x = g["tani"]["1:2"]; row("読めない走りの床を入れると語が替わる時：その単位に語を付けず、両方を並べる（床は読める走りの最大）", x["go"] == "付けない" and x["ryoutan"] == "合格" and [w[1] for w in x["yuka_de_kawaru"]] == ["合格", "間"] and any("単位に語を付けず" in y for y in g["chui"]) and g["kumi"] == "判定不能")
# ---------- 3 の 2 決め 8173613033 と、突き合わせで出た直し ----------
print("## 決め 8173613033 と、突き合わせで出た直し")
def ji_(p, v, k=7, moto=None):
    """歩 k の欄 p の数を、字 v（1e999 など、json.dumps が出さない形）に替えた行"""
    def f(L):
        i = next(i for i, x in enumerate(L) if isinstance(x, dict) and x.get("rec", {}).get("k") == k); wo(p, 123456.789, k)(L); t_ = json.dumps(L[i]); assert t_.count("123456.789") == 1; return L[:i] + [t_.replace("123456.789", v) + "\n"] + L[i + 1:]
    return f
KR = (("u_rho",), ("E",), ("umax_L",), ("umax_H",), ("kin_U",), ("kn", "drop"), ("area",)); DOKO = (("dG",), ("dw_L",), ("surf_U",), ("mass_L",), ("st_K",), ("e_G",), ("kn", "work_s"), ("E_step", "before"))
for p in KR: n_ = ".".join(p); tate(f"記録だけの欄 {n_} の NaN：done が在れば INVALID", wo(p, NAN), "INVALID", 7, "判定不能"); tate("  done も died も無ければ NOT RUN（area だけは丑で INVALID）", ryouhou(wo(p, NAN), tochuu), *(("INVALID", 2) if p == ("area",) else ("NOT RUN", 6)))
for p in DOKO: n_ = ".".join(p); tate(f"一覧に無い欄 {n_} の NaN：札は替えず、並べる", wo(p, NAN), "読める", None, "線の内", more=lambda q, g, n_=n_: any(n_ in x for x in q["chui"]))
for p in Y.KAZU_RAN: tate(f"{'.'.join(p)} が 1e999：INVALID（和から落とさない）", ji_(p, "1e999"), "INVALID", 3, "判定不能", more=lambda q, g: q["ryou"]["e_kazu"] == (59 if p not in (("stop", "curve"), ("stop", "solve")) else 60) and not g["FAIL"])
tate("  done が無くても", ryouhou(ji_(("kn", "dual_s"), "1e999"), lambda L: L[:40]), "INVALID", 3); tate("  -1e999 も、桁の多すぎる整数も", ryouhou(ji_(("kn", "dual_s"), "-1e999"), ji_(("kn", "dual_e"), "1" + "0"*400, 8)), "INVALID", 3); tate("  壊れた行の中の 1e999 も", lambda L: L[:30] + ['{"rec": {"k": 28, "kn": {"dual_s": 1e999, "du'], "INVALID", 3); tate("  area が 1e999：INVALID", ji_(("area",), "1e999"), "INVALID", 7); tate("  u_rho が 1e999：INVALID", ji_(("u_rho",), "1e999"), "INVALID", 7); tate("  dG が 1e999：並べるだけ", ji_(("dG",), "1e999"), "読める", None, "線の内", more=lambda q, g: len(q["chui"]) == 1); tate("  有限でも、e_n が無限になる dual_s（1e308）：INVALID", wo(("kn", "dual_s"), 1e308), "INVALID", 3)
tate("u_rho の欄が欠ける：INVALID", wo(("u_rho",), None), "INVALID", 7); tate("bad_w の欄が欠ける：INVALID", wo(("bad_w",), None), "INVALID", 7); tate("bad_w が 0 でないのに done：INVALID", wo(("bad_w",), 1e-3), "INVALID", 7); tate("kin_U の欄が欠ける：札は替えず、並べる", wo(("kin_U",), None), "読める", None, "線の内", more=lambda q, g: "kin_U" in q["chui"][0]); tate("読みに使わない歩（3 歩目）の状態の NaN：INVALID", None, "INVALID", 3, c=lambda k, x: {**x, "c1": x["c1"]*NAN} if k == 3 else x); tate("読みに使わない歩の状態が無い：INVALID", None, "INVALID", 7, c=lambda k, x: x if k != 3 else None)
tate("書きかけの done の行：NOT RUN", lambda L: L[:-1] + ['{"done": true, "secs": 1'], "NOT RUN", 6)
TK = lambda q, g: g["kumi"].startswith("付けない") and g["i"].startswith("付けない") and g["G4"].startswith("付けない") and "判定不能" in g["koumoku16"]
tate("頭の ten だけが違う：INVALID → 判定不能、並べて P 統括へ", hd(ten=64), "INVALID", 1, "判定不能", more=lambda q, g: g["i"] == "判定不能" and any("ten" in x for x in g["chui"])); tate("ほかの設定（粘性）が違う：(イ)・G4・組の語を付けない", hd(muL=.02), "INVALID", 5, more=TK); tate("  ten と粘性の両方：付けない", hd(ten=64, muL=.02), "INVALID", 1, more=TK); tate("  始めの状態の SHA が違う：付けない", hd(start_sha256="0"*64), "INVALID", 5, more=TK); tate("  start_sha256 が無い：欠け", nashi("start_sha256"), "INVALID", 7, "判定不能"); tate("  nami980.py の SHA が違う：付けない", lambda L: L[0]["head"]["sha256"].update({"nami980.py": "0"*64}), "INVALID", 5, more=TK); tate("  設定が違い died：INVALID、付けない", ryouhou(hd(muL=.02), owari(9, "x")), "INVALID", 2, more=TK)
C_ = ippon("W_l_48_1_60", kowasu=niru(hd(muL=.02))); g = kae({**C_, **ippon("W_l_48_2", nami(s_(.001, 0)))}); row("設定の違う走りが在っても、正しい走りの FAIL は「未達」", (g["kumi"], g["i"], g["G4"]) == ("未達",)*3); g = kae(ippon("W_l_48_1", nami(s_(.001, 0)), kowasu=niru(hd(muL=.02)))); row("設定の違う走りだけの外れ：FAIL に数えず、語を付けず、並べる", not g["FAIL"] and TK(0, g) and sum("の外" in x for x in g["chui"]) >= 1)
g = kae({**C_, **{m: q for m, q in ichi("1", d=(2.5e-4, 1e-4, 5e-5), F=1e-10).items() if m != "W_l_48_1_60"}}); row("設定の違う走りの単位は INVALID、同じ位置の正しい単位の FAIL は「未達」", g["tani"]["1:1"]["go"] == "INVALID" and g["tani"]["1:2"]["go"] == "未達" and g["kumi"] == "未達")
q = ippon("W_l_48_1_60", np.r_[A0[60][0], np.abs(AA[1:]) + .01]); g = kae(q); row("行 2 の走りを使う線 10t の単位は別に読み、走りの名と単位を並べる", g["tani"]["1:1"]["go"] in ("合格", "未達", "間") and any("Delta1/Delta2" in x and "W_l_48_1_60" in x for x in g["chui"]))
# ---------- 3 の 3 頭の台本の SHA（8174091878） ----------
print("## 頭の台本の SHA：正しい版は Y だけ、多数決をしない")
import subprocess; gs = lambda f: hashlib.sha256(subprocess.run(["git", "-C", HERE, "show", f"{Y.Y_HAN}:{f}"], capture_output=True, check=True).stdout).hexdigest()
row("定数の 17 と、借りる 6 つは、Y の commit の中身と同じ", len(Y.Y_SHA) == len(Y.Y_MEI) == 17 and all(gs(f) == h for f, h in {**Y.Y_SHA, **Y.KI_SHA}.items())); row("run980.py の SHA は、渡された値", Y.Y_MEI["run980.py"] == "62607adc174418176d7c6523fa6128b56f0e8851469680e52d1ce4e8861d136a")
def kubi(names, q=None, **sha):
    """無傷の走り（か q の走り）の、頭の台本の SHA だけを替える（None は消す）。状態は元の置き場を指す"""
    root = basho(); o = {}
    for m in names:
        s = os.path.abspath(f"{(q or {}).get(m, MOTO)}/{m}"); os.makedirs(f"{root}/{m}"); L = open(s + "/log").read().split("\n", 1); h = json.loads(L[0])
        for f, v in sha.items(): f = f.replace("__", "."); h["head"]["sha256"].pop(f, None) if v is None else h["head"]["sha256"].update({f: v})
        open(f"{root}/{m}/log", "w").write(json.dumps(h) + "\n" + L[1]); [os.symlink(f"{s}/{x}", f"{root}/{m}/{x}") for x in os.listdir(s) if x.startswith("s_")]; o[m] = Y.hashiri(root, m)
    return o
X_, Z_ = "a"*64, "b"*64; NUKE = lambda g: all(g[k].startswith("付けない（頭の台本の SHA") for k in ("kumi", "i", "G4")); SH = lambda g: [x for x in g["chui"] if x.startswith("台本の SHA：")]
g = kae(); row("無傷（14 本とも Y）：前と同じ「線の内」", g["kumi"] == "線の内" and not g["sha_wakare"] and not g["chui"])
q = kubi(["W_l_48_2"], run980__py=X_); g = kae(q); row("1 本だけ違う：その走りは INVALID、組の語を付けず、両方の SHA と走りを並べる", NUKE(g) and FD(q["W_l_48_2"]) == ("INVALID", 5) and len(SH(g)) == 2 and any("13 本" in x and "Y と同じ" in x for x in SH(g)) and any("1 本（W_l_48_2）" in x and "Y と違う" in x and X_ in x for x in SH(g)) and g["hashiri"]["W_l_48_2"]["sen11_naigai"] == "内" and g["tani"]["2:2"]["ryoutan"] == "合格")
HA = Y.ZENBU[::2]; g = kae(kubi(HA, run980__py=X_)); row("半々（7 本ずつ）：同じ", NUKE(g) and len(SH(g)) == 2 and all("7 本" in x for x in SH(g)) and not g["FAIL"])
T13 = kubi([m for m in Y.ZENBU if m != "W_l_36_1"], run980__py=X_); g = kae(T13); row("13 本が Y と違い 1 本だけ Y：多い方を正しいと見ない", NUKE(g) and [m for m in Y.ZENBU if Q0[m]["fuda"] == "読める" and g["hashiri"][m]["fuda"] == "読める"] == ["W_l_36_1"])
g = kae(kubi(Y.ZENBU, run980__py=X_)); row("全部がそろって Y と違う：同じ。読めた量は全部並べる", NUKE(g) and len(g["INVALID"]) == 14 + 6 and len(SH(g)) == 1 and "14 本" in SH(g)[0] and all(x["ryoutan"] == "合格" for x in g["tani"].values()) and all(g["hashiri"][m]["sen11_naigai"] == "内" for m in Y.FUTO5[2:]))
g = kae({**kubi(HA, run980__py=X_), **kubi([m for m in Y.ZENBU if m not in HA], run980__py=Z_)}); row("2 つに割れ、どちらも Y と違う：同じ", NUKE(g) and len(SH(g)) == 2 and all("Y と違う" in x for x in SH(g)))
SOTO_ = ippon("W_l_48_1", nami(s_(.001, 0))); g = kae({**SOTO_, **kubi(["W_l_48_3_60"], run980__py=X_)}); row("1 本が違い、Y の走りに FAIL が在る：語は付けず、FAIL と、Y の走りだけの FAIL である事を並べる", NUKE(g) and any("線 11 の外：W_l_48_1" in x for x in g["FAIL"]) and any("Y と同じで" in x and "FAIL が在る" in x for x in g["chui"]))
q = kubi(["W_l_48_1"], {"W_l_48_1": f"{OUT}/k{KAI[0] - 1}"}, run980__py=X_); g = kae(q); row("違う走りだけに線 11 の外：FAIL に数えず、外を並べる", NUKE(g) and not [x for x in g["FAIL"] if "線 11" in x] and any("線 11 の外" in x for x in g["chui"]), str(g["FAIL"])[:80])
g = kae(kubi(["W_l_48_2"], kotei980__json=X_)); row("kotei980.json（表の欄）だけが違う：同じ", NUKE(g) and all("kotei980.json" in x for x in SH(g))); g = kae(kubi(["W_l_48_2"], stop__py=X_)); row("stop.py だけが違う：同じ", NUKE(g))
q = kubi(["W_l_48_2"], run980__py=None); g = kae(q); row("run980.py の SHA が頭に無い：欠け（INVALID → 判定不能）", FD(q["W_l_48_2"]) == ("INVALID", 7) and g["kumi"] == "判定不能"); q = kubi(["W_l_48_2"], theta__py=None); g = kae(q); row("ほかのファイルが頭に無い：札は替えず、並べる", FD(q["W_l_48_2"]) == ("読める", None) and g["kumi"] == "線の内" and "theta.py" in q["W_l_48_2"]["chui"][0])
g = kae(kubi(["W_l_48_2"], atarashii__py=X_)); h = kae({**kubi(["W_l_48_2"], atarashii__py=X_), **kubi(["W_l_48_3"], atarashii__py=Z_)}); row("Y の一覧に無いファイル：並べるだけ。走りの間で違えば語を付けない", g["kumi"] == "線の内" and NUKE(h))
g = Y.hantei({**{m: Q0[m] for m in Y.DAN[1]}, **kubi(["W_l_36_1"], run980__py=X_)}, 1); row("段 1 でも同じ", NUKE(g)); b = io.StringIO()
with contextlib.redirect_stdout(b): Y.hyouji(kae(kubi(["W_l_48_2"], run980__py=X_)))
row("画面にも、全部の走りの SHA の別れと「付けない」が出て、「線の内」の文は出ない", b.getvalue().count("【必ず並べる】台本の SHA：run980.py") == 2 and "14 本：付けない" in b.getvalue() and "書いてよい文" not in b.getvalue())
# ---------- 3 の 4 始めの状態の SHA（8184284558・8184337067）と、died の前で切れた走り ----------
print("## 始めの状態の SHA と、died を書く前に切れた走り")
P1 = [Y.namae("1", M) for M in Y.HOSOI]; HN = lambda g: all(g[k].startswith("付けない（始めの状態の SHA") for k in ("kumi", "i", "G4")); HS = lambda g: [x for x in g["chui"] if x.startswith("始めの状態の SHA：")]; IV = lambda g, ms: all(g["hashiri"][m]["fuda"] == "INVALID" for m in ms)
a = A0[60].copy(); a[0] += 1e-9; SA = ippon(P1[0], a); g = kae(); row("無傷：同じ位置の 4 本は同じ SHA。格子や位置の間の違いは数えない", not g["hajime_wakare"] and g["kumi"] == "線の内" and len({q["hajime"]["atama"] for q in Q0.values()}) == 5 and all(q["hajime"]["atama"] == q["hajime"]["nakami"] for q in Q0.values()))
h1, h0 = SA[P1[0]]["hajime"]["atama"], Q0[P1[1]]["hajime"]["atama"]; g = kae(SA); row("1 本だけ始めの状態が違う（1 本ずつは読める）：その位置の 4 本が全部 INVALID、語を付けず、SHA と走りを並べる", FD(SA[P1[0]]) == ("読める", None) and HN(g) and IV(g, P1) and [m for m, x in g["hashiri"].items() if x["fuda"] != "読める"] == P1 and [g["tani"][k]["go"] for k in ("1:1", "1:2", "2:1")] == ["INVALID", "INVALID", "合格"] and len(HS(g)) == 2 and any(h1 in x and P1[0] in x and P1[1] not in x for x in HS(g)) and any(h0 in x and all(m in x for m in P1[1:]) for x in HS(g)))
row("  読めた量の線の内外は残る", g["hashiri"]["W_l_48_1"]["sen11_naigai"] == "内" and g["hashiri"]["W_l_48_1"]["sen11"] == "INVALID" and g["tani"]["1:2"]["ryoutan"] == "合格" and not g["FAIL"])
g = kae({**{P1[0]: tsukuru(basho(), P1[0], a, kowasu=niru(tochuu))}}); row("違う 1 本が途中で切れた走りでも：4 本とも INVALID", HN(g) and IV(g, P1)); g = kae({**SA, **ippon(P1[1], kowasu=niru(tochuu))}); row("同じ SHA で途中で切れた走りも、違う 1 本が在れば INVALID", HN(g) and IV(g, P1)); g = kae({**SA, P1[3]: Y.hashiri(basho(), P1[3])}); row("記録の無い（始まっていない）走りは NOT RUN のまま", HN(g) and IV(g, P1[:3]) and g["hashiri"][P1[3]]["fuda"] == "NOT RUN" and g["tani"]["1:2"]["go"] == "INVALID")
g = kae({P1[0]: tsukuru(basho(), P1[0], a, kowasu=niru(owari(9, "x")), c_kowasu=lambda k, x: x if k < 9 else None)}); row("違う 1 本が died：その走りは「止まった」（番号 2）、ほかも INVALID", HN(g) and IV(g, P1) and g["hashiri"][P1[0]]["ban"] == 2 and g["hashiri"][P1[1]]["ban"] == 5)
q = {m: tsukuru(basho(), m, np.r_[a[0], A0[Y.toku(m)[2]][1:]], e_kiroku(m, F0)) for m in P1[:2]}; g = kae(q); row("2 本ずつに割れる：どれも選ばない", HN(g) and IV(g, P1) and len(HS(g)) == 2)
UL = lambda k, x: {**x, "c1": np.r_[np.nextafter(x["c1"][0].real, 9) + 1j*x["c1"][0].imag, x["c1"][1:]]} if k == 0 else x
q = ippon("W_l_48_2_120", c_kowasu=UL); g = kae(q); row("頭の SHA と s_000 の中身が 1 ビット違う：その位置の 4 本とも INVALID、語を付けない", FD(q["W_l_48_2_120"]) == ("INVALID", 5) and HN(g) and IV(g, [Y.namae("2", M) for M in Y.HOSOI]) and [g["tani"][k]["go"] for k in ("1:1", "2:1", "2:2")] == ["合格", "INVALID", "INVALID"] and any("W_l_48_2_120 の s_000" in x and "の 頭" not in x for x in HS(g)))
g = Y.hantei({**{m: Q0[m] for m in Y.DAN[1]}, **ippon("W_l_24_1", c_kowasu=UL)}, 1); row("段 1：頭と s_000 が違う W_l_24_1 だけ INVALID。W_l_36_1 は読め、組の語は付けない", HN(g) and g["hashiri"]["W_l_24_1"]["fuda"] == "INVALID" and g["hashiri"]["W_l_36_1"]["fuda"] == "読める" and len(HS(g)) == 2); g = Y.hantei({m: Q0[m] for m in Y.DAN[1]}, 1); row("段 1：格子 24 と 36 の始めの状態の違いは数えない", not g["hajime_wakare"] and g["kumi"].startswith("（段 1"))
g = kae({**SA, **ippon("W_l_48_2", nami(s_(.001, 0)))}); row("ほかの位置に FAIL が在る：語は付けず、FAIL を並べる（版の SHA の違いと同じ扱い）", HN(g) and any("W_l_48_2" in x for x in g["FAIL"]) and any("FAIL が在る" in x for x in g["chui"])); g = kae({**SA, **ippon("W_l_48_1", nami(s_(.001, 0)))}); row("その位置の線の外は、FAIL に数えず並べる", HN(g) and not g["FAIL"] and any("線 11 の外" in x for x in g["chui"]))
q = ippon(P1[0], kowasu=niru(nashi("start_sha256"))); g = kae(q); row("頭に SHA が無く、s_000 はほかと同じ：欠けだけ（その走りだけ INVALID、判定不能）", g["kumi"] == "判定不能" and not g["hajime_wakare"] and g["hashiri"][P1[1]]["fuda"] == "読める"); q = {P1[0]: tsukuru(basho(), P1[0], a, kowasu=niru(nashi("start_sha256")))}; g = kae(q); row("  s_000 がほかと違えば、位置の全部", HN(g) and IV(g, P1))
g = kae({**SA, **kubi(["W_l_48_3"], run980__py=X_)}); row("版の SHA も始めの状態も違う：両方の訳を書く", g["kumi"].startswith("付けない") and "台本の SHA" in g["kumi"] and "始めの状態" in g["kumi"] and SH(g) and HS(g))
KI_ = lambda *f: ryouhou(*[wo(p, v, 37) for p, v in f], tochuu)      # tochuu の最後の行は歩 37
tate("最後の行の area が NaN（died を書く前に切れた）：INVALID", KI_((("area",), NAN)), "INVALID", 2, "判定不能", more=lambda q, g: "この組で止まった" in q["wake"][0] and "歩 37" in q["wake"][0] and not g["FAIL"] and g["tani"]["1:1"]["go"] == "INVALID"); tate("  area が 1e999", ryouhou(ji_(("area",), "1e999", 37), tochuu), "INVALID", 2); tate("  bad_w が正", KI_((("bad_w",), 1e-9)), "INVALID", 2); tate("  bad_w が NaN", KI_((("bad_w",), NAN)), "INVALID", 2); tate("  その後に、書きかけの行（{\"di）が在っても", ryouhou(KI_((("bad_w",), 1e-9)), lambda L: L + ['{"di']), "INVALID", 2); tate("  60 歩目（終わりの歩）で切れても", ryouhou(wo(("area",), NAN, 60), lambda L: L[:-1]), "INVALID", 2)
tate("  最後の行でない area の NaN（後で続けて、また切れた）：INVALID（8190287283 の丑）", ryouhou(wo(("area",), NAN, 30), tochuu), "INVALID", 2, "判定不能", more=lambda q, g: "歩 30" in q["wake"][0] and "log の行 33" in q["wake"][0]); tate("  最後の行でない bad_w も INVALID（resumed の行を挟む）", ryouhou(wo(("bad_w",), 1e-9, 30), tochuu, lambda L: L[:34] + [dict(resumed=31)] + L[34:]), "INVALID", 2, "判定不能"); tate("  最後の行でない bad_w が NaN も INVALID", ryouhou(wo(("bad_w",), NAN, 30), tochuu), "INVALID", 2); tate("  最後の行でない area が 1e999 も INVALID", ryouhou(ji_(("area",), "1e999", 30), tochuu), "INVALID", 2); tate("  最後の行でない bad_w で paused で終わる形も INVALID", ryouhou(wo(("bad_w",), 1e-9, 30), tochuu, lambda L: L + [dict(paused=37, secs=1.)]), "INVALID", 2); tate("  最後の行でない、ほかの記録の欄の NaN は、前のまま NOT RUN", ryouhou(wo(("kin_U",), NAN, 30), tochuu), "NOT RUN", 6); tate("  最後の行の、ほかの記録の欄（kin_U・dG）の NaN も、前のまま NOT RUN", KI_((("kin_U",), NAN), (("dG",), NAN)), "NOT RUN", 6); tate("  最後の行が正しい歩なら NOT RUN", tochuu, "NOT RUN", 6); tate("  done が在れば、前のまま欠け・食い違いの INVALID", wo(("area",), NAN, 60), "INVALID", 7)
# ---------- 4 S0 と入口 ----------
print("## 床の S0 と、開く前の門")
def s0(name="S0_l_48_1", f=None, kiru=None):
    n = int(name.split("_")[2]); tau = 1.8/n**2; K = round(.375/tau); r = basho(); os.makedirs(f"{r}/{name}"); h = dict(Y.yoyaku_atama("W_l_24_1"), name=name, kind="S0", N=n, Nc=2*n//3, M=round(1/tau), NTH=64*(2*n//3), center=[.5, .5], T=1., tau=tau, force=False, load=False, ten=64, hyou=Y.SM_SHA)
    L = [dict(head=h)] + [dict(rec=dict(k=k, u_rho=1e-13*(1 + (k == K)) if k <= K else 9e-13)) for k in range(K + 6)]; f and f(L); open(f"{r}/{name}/log", "w").write("".join(json.dumps(x) + "\n" for x in L[:kiru])); return f"{r}/{name}"
D48 = s0(); row("S0：時刻 .375 ちょうどまでの最大（後の歩は入れない）", Y.yomu_s0(D48) == ("S0_l_48_1", 2e-13)); row("  格子 24 でも", Y.yomu_s0(s0("S0_l_24_1"))[1] == 2e-13)
for w, d in (("途中で切れた", s0(kiru=100)), ("u_rho が NaN", s0(f=lambda L: L[5]["rec"].update(u_rho=NAN))), ("u_rho が 1e999", s0(f=lambda L: L.__setitem__(5, dict(rec=dict(k=4, u_rho=10**400))))), ("頭の滴が違う", s0(f=lambda L: L[0]["head"].update(drop="h"))), ("頭が 256 点", s0(f=lambda L: L[0]["head"].update(ten=256))), ("渡されていない", None)): row(f"  {w} S0 では開かない", "開かない" in (tomaru(lambda: Y.yomu_s0(d)) or ""))
NM = []; mon = lambda v, k: NM.append((v, k)) or "0"*40
def yobu(*a, nmon=mon):
    b = io.StringIO()
    with contextlib.redirect_stdout(b): e = tomaru(lambda: Y.main(list(a), nmon))
    return e, b.getvalue()
os.makedirs(MOTO + "/W_l_48_1_480"); e, b = yobu(MOTO, "--dan", "2"); row("値を開かない読み：札だけ。W_l_48_1_480 は数えない", e is None and b.count("：読める（") == 14 and "数えない置き場（組の名でない）：W_l_48_1_480" in b and "値は開いていない" in b and not NM)
r_ = basho(); [os.symlink(os.path.abspath(f"{MOTO}/{m}"), f"{r_}/{m}") for m in Y.ZENBU if m != P1[0]]; tsukuru(r_, P1[0], a, e_kiroku(P1[0], F0)); e, b = yobu(r_, "--dan", "2"); row("値を開かない読みでも、頭の始めの状態の SHA の違いを出す", e is None and "始めの状態の SHA（頭だけを見た）が 格子 48・位置 1 の中で違う" in b and h1 in b)
F = OUT + "/o.json"; e, b = yobu(MOTO, "--dan", "2", "--hiraku", "--ki", KI, "--out", F); row("--s0 が無いと、値を出さずに止まる", "S0" in e and "| E |" not in b and not NM); e, b = yobu(MOTO, "--dan", "2", "--hiraku", "--ki", KI, "--out", F, "--s0", D48); o = json.load(open(F)); row("端から端まで：許しの組の名を聞き、14 本を読む", e is None and NM == [(Y.HYOU, "980-Wl-256-dan2")] and "14 本：線の内" in b and o["kumi"] == "線の内" and o["S0"]["saidai"] == 2e-13); print("\n".join("    " + x for x in b.splitlines()))
def damena(v, k): raise SystemExit("開かない：許しの行が無い")
e, b = yobu(MOTO, "--dan", "1", "--hiraku", "--ki", KI, "--out", OUT + "/o1.json", nmon=damena); row("許しの行が無いと、値を出さずに止まる", "許し" in e and "|" not in b and not os.path.exists(OUT + "/o1.json")); e, b = yobu(MOTO, "--dan", "1", "--hiraku", "--ki", KI, "--out", OUT + "/o1.json"); row("段 1 の端から端まで", e is None and NM[-1][1] == "980-Wl-256-dan1" and "2 本（段 1）" in b)
shutil.move(MOTO + "/W_l_48_3", OUT + "/yoke"); a = (MOTO, "--dan", "2", "--hiraku", "--ki", KI, "--out", F, "--s0", D48); e, b = yobu(*a); row("流していない走りが在ると、P 統括の番号が無い限り開かない", "終わっていない" in e); e, b = yobu(*a, "--kime", "8170934305"); row("  番号が在れば開き、NOT RUN と書く", e is None and "【NOT RUN】W_l_48_3" in b and "14 本：判定不能" in b); shutil.move(OUT + "/yoke", MOTO + "/W_l_48_3")
k2 = OUT + "/ki2"; shutil.copytree(KI, k2); open(k2 + "/crest/step/curve.py", "a").write("\n"); row("木の curve.py が見た版と違うと、開かない", "見た版と違う" in (tomaru(lambda: Y.kariru(k2)) or ""))
print(f"\n{KZ[0]} 行、外れ {len(BAD)}"); [print("外れ：" + x) for x in BAD]; sys.exit(bool(BAD))
